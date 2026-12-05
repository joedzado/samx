#!/bin/sh
# Rebuild the `samx flagstat` / `samx idxstats` fixtures in this directory with the reference
# samtools image. Run on helium from the repo root: scripts/hx 'sh tests/data/small/flagstat/make.sh'
# (then copy tests/data/small/flagstat/ back: hx only syncs tests/expected/ and metrics/).
set -eu
cd "$(dirname "$0")"
T=$(mktemp -d "${TMPDIR:-/tmp}/samx-fsgen.XXXXXX")
python3 gen.py "$T"
ref() { docker run --rm --network=none -v "$T:/t" -v "$PWD:/o" -w /t samx-reference:1.25 sh -c "$1"; }
ref '
  set -eu
  cp ref.fa /o/ref.fa && samtools faidx /o/ref.fa
  for s in mix other two_refs hdronly odd norefs revisit outoforder unplaced_first unplaced_revisit; do
    samtools view -b --no-PG -o /o/$s.bam $s.sam
  done
  cp mix.sam norefs.sam hdronly.sam nosq.sam unknown_ref.sam odd.sam revisit.sam outoforder.sam unplaced_first.sam unplaced_revisit.sam cigarlen_bad.sam cigarlen_ok.sam qual_bad.sam nonl.sam blankline.sam auxtags.sam bad_flag.sam bad_pos.sam bad_mapq.sam bad_cigar.sam bad_fields.sam cigarlen_bad_unmapped.sam cigar_max.sam cigar_toolong.sam cigar_huge.sam /o/
  bgzip -c mix.sam > /o/mix.sam.gz
  cd /o
  samtools index mix.bam
  samtools index other.bam
  samtools index two_refs.bam
  samtools index hdronly.bam
  samtools index mix.sam.gz
  cp mix.bam noidx.bam
  cp mix.bam mix_csi.bam && samtools index -c mix_csi.bam
  cp mix.bam mix_extbai.bam && samtools index -o mix_extbai.bai mix_extbai.bam
  cp mix.bam mix_extcsi.bam && samtools index -c -o mix_extcsi.csi mix_extcsi.bam
  cp mix.bam mix_both.bam && cp mix.bam.bai mix_both.bam.bai && samtools index -c -o mix_both.bam.csi other.bam
  samtools index -c -m 10 -o mix_m10.csi mix.bam
  samtools view -C --no-PG -T ref.fa -o mix.cram mix.sam
  samtools index mix.cram
  samtools view -C --no-PG -T ref.fa --output-fmt-option version=3.0 -o mix_v30.cram mix.sam
  samtools view -C --no-PG --output-fmt-option no_ref=1 -o mix_noref.cram mix.sam
  samtools view -C --no-PG -T ref.fa --output-fmt-option embed_ref=1 -o mix_embed.cram mix.sam
  samtools view -C --no-PG -T ref.fa --output-fmt-option seqs_per_slice=100 --output-fmt-option multi_seq_per_slice=1 -o mix_multi.cram mix.sam
  samtools view -C --no-PG -T ref.fa -o hdronly.cram hdronly.sam
  # Damaged inputs.
  head -c 9000 mix.bam > trunc.bam
  cp mix.bam corrupt.bam && printf "\377\377\377\377" | dd of=corrupt.bam bs=1 seek=6000 conv=notrunc 2>/dev/null
  n=$(wc -c < mix.bam) && head -c $((n - 28)) mix.bam > noeof.bam
  head -c 3000 mix.cram > trunc.cram
  : > empty.sam
  : > empty.bam
  # Damaged or unusual indexes (used with -X or ##idx##).
  printf "not an index\n" > badidx_garbage.bai
  head -c 100 mix.bam.bai > badidx_trunc.bai
  n=$(wc -c < mix.bam.bai) && head -c $((n - 8)) mix.bam.bai > idx_nonocoor.bai
  n=$(wc -c < mix.bam.bai) && head -c $((n - 3)) mix.bam.bai > idx_shortnocoor.bai
  bgzip -c mix.bam.bai > idx_bgzf.bai
  gzip -nc mix.bam.bai > idx_gzip.bai
  n=$(wc -c < mix_csi.bam.csi) && head -c $((n - 40)) mix_csi.bam.csi > badidx_trunc.csi
'
# Raw BAM edits (reference id out of range) are done here; BGZF via the image's bgzip.
ref 'bgzip -dc /o/two_refs.bam > /t/two_refs.raw'
python3 - "$T" <<'EOF'
import struct, sys
t = sys.argv[1]
raw = bytearray(open(f"{t}/two_refs.raw", "rb").read())
l_text = struct.unpack_from("<i", raw, 4)[0]
p = 8 + l_text
n_ref = struct.unpack_from("<i", raw, p)[0]
p += 4
for _ in range(n_ref):
    l_name = struct.unpack_from("<i", raw, p)[0]
    p += 4 + l_name + 4
first = p
for name, off, val in [("badtid", 4, 7), ("badmtid", 24, 9), ("negtid", 4, -2)]:
    b = bytearray(raw)
    struct.pack_into("<i", b, first + off, val)
    open(f"{t}/{name}.raw", "wb").write(b)
EOF
ref 'for s in badtid badmtid negtid; do bgzip -c /t/$s.raw > /o/$s.bam; done'
# BAI variants: without the stats pseudo-bin (old samtools), and with a duplicated bin number.
python3 - . <<'EOF2'
import struct, sys
d = sys.argv[1]
b = open(f"{d}/mix.bam.bai", "rb").read()
p = 8
n_ref = struct.unpack_from("<i", b, 4)[0]
nometa, dup = bytearray(b"BAI\1" + struct.pack("<i", n_ref)), bytearray(b"BAI\1" + struct.pack("<i", n_ref))
for r in range(n_ref):
    n_bin = struct.unpack_from("<i", b, p)[0]; p += 4
    bins = []
    for _ in range(n_bin):
        key, n_chunk = struct.unpack_from("<Ii", b, p)
        bins.append((key, b[p:p + 8 + 16 * n_chunk])); p += 8 + 16 * n_chunk
    n_intv = struct.unpack_from("<i", b, p)[0]
    lin = b[p:p + 4 + 8 * n_intv]; p += 4 + 8 * n_intv
    keep = [x for k, x in bins if k != 37450]
    nometa += struct.pack("<i", len(keep)) + b"".join(keep) + lin
    dupbins = keep + keep[:1] if keep and r == 0 else keep
    dup += struct.pack("<i", len(dupbins)) + b"".join(dupbins) + lin
nometa += b[p:]
dup += b[p:]
open(f"{d}/idx_nometa.bai", "wb").write(nometa)
open(f"{d}/badidx_dupbin.bai", "wb").write(dup)
EOF2
rm -rf "$T"
ls -l
