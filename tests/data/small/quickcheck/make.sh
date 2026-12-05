#!/bin/sh
# Rebuild the `samx quickcheck` fixtures in this directory with the reference samtools image.
# Run on helium from the repo root: sh tests/data/small/quickcheck/make.sh
# (then copy tests/data/small/quickcheck/ back: hx only syncs tests/expected/ and metrics/).
set -eu
cd "$(dirname "$0")"
T=$(mktemp -d "${TMPDIR:-/tmp}/samx-qcgen.XXXXXX")
python3 gen.py "$T"
ref() { docker run --rm --network=none -v "$T:/t" -v "$PWD:/o" -w /t samx-reference:1.25 sh -c "$1"; }
ref '
  set -eu
  for f in ref.fa ok.sam ok_crlf.sam nosq.sam hdonly.sam sqonly.sam headerless.sam headerless_mapped.sam \
      bad_sq_noln.sam bad_sq_ln0.sam bad_sq_nosn.sam bad_sq_dup.sam bad_sq_duplen.sam bad_rg_noid.sam \
      bad_pg_noid.sam bad_type.sam bad_type_digit.sam bad_tag_short.sam bad_tag_notab.sam bad_at_only.sam \
      ok_co_bare.sam ok_sq_big.sam ok_sq_negln.sam ok_sq_lnjunk.sam ok_hd_late.sam s.fa s.fq s.vcf s.bed \
      text.txt empty.sam garbage.bin htsget.json x.crypt4gh x.d4 bcf_raw.bcf razf.gz zstd.sam.zst \
      xz.sam.xz xz.vcf.xz bz2.sam.bz2 bz2_empty.bz2 gzip_trunc.sam.gz bgzf_tiny.gz; do
    cp $f /o/$f
  done
  cd /o
  samtools faidx ref.fa
  samtools view -b --no-PG -o ok.bam ok.sam
  samtools view -b --no-PG -o nosq.bam nosq.sam
  samtools view -C --no-PG -T ref.fa -o ok.cram ok.sam
  samtools view -C --no-PG -T ref.fa --output-fmt-option version=2.1 -o ok_v21.cram ok.sam
  samtools view -C --no-PG -T ref.fa --output-fmt-option version=3.1 -o ok_v31.cram ok.sam
  samtools view -C --no-PG -o nosq.cram nosq.sam
  samtools index ok.bam
  samtools index -c -o ok.bam.csi ok.bam
  samtools index ok.cram
  bgzip -c ok.sam > ok.sam.gz
  bgzip -c -i -I ok.sam.gz.gzi ok.sam > ok_idx.sam.gz
  gzip -nc ok.sam > ok_gzip.sam.gz
  bgzip -c nosq.sam > nosq.sam.gz
  bgzip -c s.fa > s.fa.gz
  bgzip -c s.fq > s.fq.gz
  bgzip -c s.vcf > s.vcf.gz
  tabix -p vcf s.vcf.gz
  bgzip -c bcf_raw.bcf > s.bcf
  bgzip -c text.txt > text.txt.gz
  # Damaged BGZF and CRAM files.
  n=$(wc -c < ok.bam); head -c $((n - 28)) ok.bam > noeof.bam
  head -c 700 ok.bam > trunc.bam
  head -c 20 ok.bam > trunc20.bam
  n=$(wc -c < ok.sam.gz); head -c $((n - 28)) ok.sam.gz > noeof.sam.gz
  n=$(wc -c < s.vcf.gz); head -c $((n - 28)) s.vcf.gz > noeof.vcf.gz
  tail -c 28 ok.bam > eofonly.bam
  cp ok.bam corrupt_block.bam
  printf "\377\377\377\377\377\377\377\377" | dd of=corrupt_block.bam bs=1 seek=40 conv=notrunc 2>/dev/null
  cp ok.bam badcrc.bam
  n=$(wc -c < ok.bam)
  n=$(od -An -tu2 -j16 -N2 ok.bam | tr -d " ")
  printf "\0\0\0\0" | dd of=badcrc.bam bs=1 seek=$((n - 7)) conv=notrunc 2>/dev/null
  n=$(wc -c < ok.cram); head -c $((n - 38)) ok.cram > noeof.cram
  n=$(wc -c < ok_v21.cram); head -c $((n - 30)) ok_v21.cram > noeof_v21.cram
  head -c 700 ok.cram > trunc.cram
  head -c 26 ok.cram > cram_defonly.cram
  head -c 10 ok.cram > cram_short.cram
  bgzip -dc ok.bam > /t/ok.raw
'
# Hand-edited BAM headers (raw BAM from the image, BGZF again via the image's bgzip).
python3 - "$T" <<'EOF'
import struct, sys
t = sys.argv[1]
raw = open(f"{t}/ok.raw", "rb").read()
l_text = struct.unpack_from("<i", raw, 4)[0]
text = raw[8:8 + l_text]
p = 8 + l_text
n_ref = struct.unpack_from("<i", raw, p)[0]
q = p + 4
for _ in range(n_ref):
    l_name = struct.unpack_from("<i", raw, q)[0]
    q += 4 + l_name + 4
refs = raw[p + 4:q]
body = raw[q:]

def bam(text, n_ref, refs, body):
    return b"BAM\1" + struct.pack("<i", len(text)) + text + struct.pack("<i", n_ref) + refs + body

out = {
    "badtext.bam.raw": bam(b"@SQ\tSN:c1\n", n_ref, refs, body),
    "nultext.bam.raw": bam(text[:20] + b"\0junk", n_ref, refs, body),
    "notext.bam.raw": bam(b"", n_ref, refs, body),
    "norefs.bam.raw": bam(b"@HD\tVN:1.6\n", 0, b"", b""),
    "negnref.bam.raw": bam(text, -1, b"", b""),
    "badmagic.bam.raw": b"BAM\2" + raw[4:],
    "hdrtrunc.bam.raw": raw[:8 + l_text // 2],
    "badnamelen.bam.raw": bam(text, 1, struct.pack("<i", 0) + struct.pack("<i", 10), b""),
}
for k, v in out.items():
    open(f"{t}/{k}", "wb").write(v)
EOF
ref '
  set -eu
  for s in badtext nultext notext norefs negnref badmagic hdrtrunc badnamelen; do
    bgzip -c /t/$s.bam.raw > /o/$s.bam
  done
  cp /t/ok.raw /o/ok_raw.bam
  gzip -nc /t/ok.raw > /o/ok_gzip.bam
'
rm -rf "$T"
ls -l
