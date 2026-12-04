#!/usr/bin/env bash
# Dot-bracket MFE structures for EVERY screened circle (161,292,329: rods and
# not_rods), folded exactly as stage 4 folded them (RNAfold --circ --noPS,
# ViennaRNA 2.7.2, env circpipe). Stage 4 kept only features computed from the
# structures; stage 7 refolded the rods only.
#
# Input: the 95 stage 4 chunk FASTAs (2-line, header first token = sample_name).
# Each chunk is dealt round-robin into PER_CHUNK parts (records keep input
# order); NJOBS single-threaded RNAfold processes pull parts from a queue.
# Work and output live in 08_dotbracket_all/work on watson. A part is done only when every record came
# back with a structure as long as its sequence. Resume-safe: re-run to continue.
#
# Output rows follow screen.parquet's row order. Checks at assembly: every
# screened circle exactly once, structure length == length == screen.parquet
# length, and every rod identical to stage 7's rods_dotbracket.tsv.zst.
#
# Upload: if $W/S3_DEST exists ("<aws profile> <s3 uri>"), the final file is
# uploaded and verified by streaming it back through md5sum. Otherwise the
# upload is skipped (UPLOAD.SKIPPED) and the Franklin copy is the result.
set -uo pipefail
ROOT=/watson/rnalab/dzhu/k2-circ-runs
CHUNKS=$ROOT/04_rod_screen/chunks
SCREEN=$ROOT/06_package/upload/run-2026-11/04_rod_screen/screen.parquet
RODS_DB=$ROOT/07_dotbracket/rods_dotbracket.tsv.zst
W=/watson/rnalab/dzhu/k2-circ-runs/08_dotbracket_all/work
PY=/watson/rnalab/dzhu/.conda/envs/features/bin/python
PER_CHUNK=${PER_CHUNK:-44}          # 95 x 44 = 4,180 parts, ~38.6k records each
NJOBS=${NJOBS:-416}                 # 480 cores minus 64 kept free for Robert
NICE=${NICE:-10}
N_EXPECT=161292329
OUTNAME=screen_dotbracket.tsv.zst
OUT=$W/$OUTNAME
mkdir -p "$W/parts" "$W/out" "$W/tmp"
cd "$W"
source /opt/miniconda3/etc/profile.d/conda.sh
conda activate circpipe
say(){ echo "[$(TZ=America/New_York date '+%m-%d %H:%M:%S %Z')] $*"; }

# ---- split -----------------------------------------------------------------
split_chunk() {
    c=$1; b=$(basename "$c")
    [ -e "parts/$b.SPLIT" ] && return 0
    rm -f parts/${b}_p*.fa
    gawk -v n="$PER_CHUNK" -v b="$b" '
      NR%2==1 { if (substr($0,1,1)!=">") { print "bad header "b" line "NR > "/dev/stderr"; exit 1 }
                split(substr($0,2), t, /[ \t]/); id=t[1]; next }
      { k++; f=sprintf("parts/%s_p%02d.fa", b, (k-1)%n)
        print ">"id"|"length($0)"\n"$0 > f }
      END { if (NR%2) exit 1; print k > ("parts/" b ".n") }' "$c" || { echo "FAIL split $b"; return 1; }
    want=$(cat "$ROOT/04_rod_screen/logs/$b.done")
    [ "$(cat parts/$b.n)" -eq "$want" ] || { echo "FAIL split $b n=$(cat parts/$b.n) want=$want"; return 1; }
    touch "parts/$b.SPLIT"
}
export -f split_chunk; export PER_CHUNK ROOT

if [ ! -e SPLIT.DONE ]; then
    say "splitting $(ls $CHUNKS | wc -l) chunks into $PER_CHUNK parts each"
    ls "$CHUNKS"/chunk_* | xargs -P 32 -I{} bash -c 'split_chunk {}'
    ns=$(ls parts/*.SPLIT | wc -l); nc=$(ls $CHUNKS | wc -l)
    [ "$ns" -eq "$nc" ] || { say "only $ns of $nc chunks split"; exit 1; }
    tot=$(cat parts/*.n | awk '{s+=$1} END{print s}')
    [ "$tot" -eq "$N_EXPECT" ] || { say "split total $tot != $N_EXPECT"; exit 1; }
    touch SPLIT.DONE
    say "split done: $tot records, $(ls parts/*.fa | wc -l) parts"
fi

# ---- fold ------------------------------------------------------------------
fold_part() {
    p=$1; b=$(basename "$p" .fa)
    [ -e "out/$b.done" ] && return 0
    nice -n "$NICE" RNAfold --circ --noPS --jobs=1 < "$p" > "out/$b.raw" 2> "out/$b.err" \
        || { echo "FAIL $b rc"; return 1; }
    # record: >sample_name|length / sequence / structure ( mfe)
    gawk -v part="$b" '
      NR%3==1 { split(substr($0,2), h, "|"); next }
      NR%3==2 { seqlen=length($0); next }
      { i=index($0," "); s=substr($0,1,i-1); m=substr($0,i); gsub(/[() ]/,"",m)
        if (length(s)!=h[2] || seqlen!=h[2] || m=="") { bad++ }
        print h[1]"\t"h[2]"\t"m"\t"s; n++ }
      END { if (bad || NR%3) { print part": bad="bad" lines="NR > "/dev/stderr"; exit 1 } }
    ' "out/$b.raw" > "out/$b.tsv" || { echo "FAIL $b parse"; return 1; }
    nin=$(grep -c '^>' "$p"); nout=$(wc -l < "out/$b.tsv")
    [ "$nin" -eq "$nout" ] || { echo "FAIL $b in=$nin out=$nout"; return 1; }
    rm -f "out/$b.raw"
    echo "$nout" > "out/$b.done"
}
export -f fold_part; export NICE

if [ ! -e FOLD.DONE ]; then
    npart=$(ls parts/*.fa | wc -l)
    say "folding $npart parts, $NJOBS at a time, nice $NICE"
    # longest-running parts are not known in advance; queue order is fine
    ls parts/*.fa | xargs -P "$NJOBS" -I{} bash -c 'fold_part {}'
    ndone=$(ls out/*.done 2>/dev/null | wc -l)
    [ "$ndone" -eq "$npart" ] || { say "only $ndone of $npart parts done"; exit 1; }
    touch FOLD.DONE
    say "fold done"
fi

# ---- assemble + check --------------------------------------------------------
if [ ! -e "$OUT" ]; then
    say "assembling"
    $PY - "$SCREEN" "$RODS_DB" "$N_EXPECT" <<'PYEOF' || exit 1
import sys, duckdb
screen, rods, n_expect = sys.argv[1], sys.argv[2], int(sys.argv[3])
c = duckdb.connect()
c.execute("SET threads=64; SET memory_limit='350GB'; SET temp_directory='tmp'; SET preserve_insertion_order=false")
c.execute("""CREATE TABLE t AS SELECT * FROM read_csv('out/*.tsv', delim='\t', header=false, quote='', escape='',
   columns={'sample_name':'VARCHAR','length':'INTEGER','mfe':'DOUBLE','dot_bracket':'VARCHAR'})""")
n, nu = c.execute("SELECT count(*), count(DISTINCT sample_name) FROM t").fetchone()
assert n == nu == n_expect, ("rows/unique", n, nu)
assert c.execute("SELECT count(*) FROM t WHERE length(dot_bracket) <> length OR mfe IS NULL").fetchone()[0] == 0
c.execute(f"CREATE TABLE s AS SELECT file_row_number AS idx, sample_name, length, predicted_class FROM read_parquet('{screen}', file_row_number=true)")
c.execute("CREATE TABLE j AS SELECT s.idx, s.predicted_class, t.*, s.length AS slen FROM s JOIN t USING (sample_name)")
nj, bad = c.execute("SELECT count(*), count(*) FILTER (WHERE length <> slen) FROM j").fetchone()
assert nj == n_expect and bad == 0, ("join to screen.parquet", nj, bad)
c.execute(f"""CREATE TABLE r AS SELECT * FROM read_csv('{rods}', delim='\t', header=true, quote='', escape='',
   columns={{'sample_name':'VARCHAR','length':'INTEGER','mfe':'DOUBLE','dot_bracket':'VARCHAR'}})""")
nr, nrj, rbad = c.execute("""SELECT (SELECT count(*) FROM r), count(*),
    count(*) FILTER (WHERE r.dot_bracket <> j.dot_bracket OR r.mfe <> j.mfe)
    FROM r JOIN j USING (sample_name)""").fetchone()
nrod = c.execute("SELECT count(*) FROM j WHERE predicted_class='rod'").fetchone()[0]
print(f"rods: stage7 {nr}, matched {nrj}, rod calls {nrod}, differing {rbad}")
assert nr == nrj == nrod and rbad == 0, ("rods vs stage 7", nr, nrj, nrod, rbad)
c.execute("COPY (SELECT sample_name, length, mfe, dot_bracket FROM j ORDER BY idx) TO 'tmp/screen_dotbracket.tsv' (FORMAT csv, DELIMITER '\t', HEADER true, QUOTE '')")
print("rows", n)
PYEOF
    zstd -q -19 -T64 tmp/screen_dotbracket.tsv -o "tmp/$OUTNAME" || exit 1
    nl=$(zstd -dc "tmp/$OUTNAME" | wc -l)
    [ "$nl" -eq $((N_EXPECT + 1)) ] || { say "compressed file has $nl lines"; exit 1; }
    rm -f tmp/screen_dotbracket.tsv
    mv "tmp/$OUTNAME" "$OUT"
    (cd "$W" && md5sum "$OUTNAME" > "$OUTNAME.md5")
    say "assembled: $(ls -l "$OUT" | awk '{print $5}') bytes, md5 $(cut -d' ' -f1 "$OUT.md5")"
fi

# ---- upload ------------------------------------------------------------------
if [ ! -e UPLOAD.DONE ]; then
    if [ -s S3_DEST ]; then
        read -r PROFILE DEST < S3_DEST
        DEST=${DEST%/}/$OUTNAME
        say "uploading to $DEST (profile $PROFILE)"
        aws s3 cp --profile "$PROFILE" --only-show-errors "$OUT" "$DEST" || { say "upload failed"; exit 1; }
        got=$(aws s3 cp --profile "$PROFILE" --only-show-errors "$DEST" - | md5sum | cut -d' ' -f1)
        want=$(cut -d' ' -f1 "$OUT.md5")
        [ "$got" = "$want" ] || { say "S3 md5 $got != $want"; exit 1; }
        DIR=${DEST%/*}
        aws s3 cp --profile "$PROFILE" --only-show-errors "$OUT.md5" "$DIR/MD5SUMS" || { say "MD5SUMS upload failed"; exit 1; }
        if [ -s "$ROOT/08_dotbracket_all/README_s3.md" ]; then
            aws s3 cp --profile "$PROFILE" --only-show-errors "$ROOT/08_dotbracket_all/README_s3.md" "$DIR/README.md" \
                || { say "README upload failed"; exit 1; }
        fi
        echo "$DEST $want" > UPLOAD.DONE
        say "upload verified"
        # scratch (split FASTAs, per-part TSVs) is no longer needed once S3 holds a verified copy
        rm -rf parts out tmp
        say "scratch removed; local copy kept at $OUT"
    else
        say "no S3_DEST file: upload skipped, result stays at $OUT"
        touch UPLOAD.SKIPPED
    fi
fi
touch DOTBRACKET_ALL.DONE
say "done"
