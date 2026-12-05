#!/bin/sh
# Rebuild the `samx head` fixtures in this directory with the reference samtools image.
# Run on helium from the repo root: sh tests/data/small/head/make.sh
# (then copy tests/data/small/head/ back: hx only syncs tests/expected/ and metrics/).
set -eu
cd "$(dirname "$0")"
T=$(mktemp -d "${TMPDIR:-/tmp}/samx-headgen.XXXXXX")
python3 gen.py "$T"
ref() { docker run --rm --network=none -v "$T:/t" -v "$PWD:/o" -w /t samx-reference:1.25 sh -c "$1"; }
ref '
  set -eu
  for f in ref.fa refnames.fai ok.sam ok_crlf.sam ok_nonl.sam hdr_odd.sam nosq.sam nosq_unmapped.sam \
      headerless.sam headerless_mapped.sam fixups.sam badrec.sam badcigar.sam blankline.sam badhdr.sam \
      gzip.sam.gz gzip_trunc.sam.gz s.fa s.fq bad.fq bad_prefix.fq noplus.fq crlf.fa s.vcf empty.sam \
      text.txt; do
    cp $f /o/$f
  done
  cd /o
  samtools faidx ref.fa
  samtools view -b --no-PG -o ok.bam ok.sam
  samtools view -b --no-PG -o fixups.bam fixups.sam
  samtools view -b --no-PG -o hdr_odd.bam hdr_odd.sam
  samtools view -C --no-PG -T ref.fa -o ok.cram ok.sam
  samtools view -C --no-PG -T ref.fa --output-fmt-option version=2.1 -o ok_v21.cram ok.sam
  samtools view -C --no-PG -T ref.fa --output-fmt-option version=3.1 -o ok_v31.cram ok.sam
  samtools view -C --no-PG -T ref.fa --output-fmt-option seqs_per_slice=20 -o multi.cram ok.sam
  samtools view -C --no-PG -T ref.fa -o hdr_odd.cram hdr_odd.sam
  samtools view -C --no-PG -T ref.fa -o fixups.cram fixups.sam
  bgzip -c ok.sam > ok.sam.gz
  bgzip -c s.fa > s.fa.gz
  bgzip -c s.fq > s.fq.gz
  n=$(wc -c < ok.bam); head -c $((n - 28)) ok.bam > noeof.bam
  head -c 2500 ok.bam > trunc.bam
  head -c 3000 ok.cram > trunc.cram
  bgzip -dc ok.bam > /t/ok.raw
'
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

# The first records only, then a record whose reference id is out of range.
first = q
for _ in range(3):
    first += 4 + struct.unpack_from("<i", raw, first)[0]
bad = bytearray(raw[first:first + 4 + struct.unpack_from("<i", raw, first)[0]])
struct.pack_into("<i", bad, 4, 9)
out = {
    "nonl_text.bam.raw": bam(text.rstrip(b"\n"), n_ref, refs, body),
    "nul_text.bam.raw": bam(text[:30] + b"\0@CO\thidden\n", n_ref, refs, body),
    "notext.bam.raw": bam(b"", n_ref, refs, body),
    "crlf_text.bam.raw": bam(text.replace(b"\n", b"\r\n"), n_ref, refs, body),
    "badtid.bam.raw": raw[:first] + bytes(bad),
    "hdrtrunc.bam.raw": raw[:8 + l_text // 2],
}
for k, v in out.items():
    open(f"{t}/{k}", "wb").write(v)
EOF
ref '
  set -eu
  for s in nonl_text nul_text notext crlf_text badtid hdrtrunc; do
    bgzip -c /t/$s.bam.raw > /o/$s.bam
  done
  cp /t/ok.raw /o/ok_raw.bam
  gzip -nc /t/ok.raw > /o/ok_gzip.bam
'
rm -rf "$T"
ls -l
