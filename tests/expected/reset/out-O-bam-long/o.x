@HD	VN:1.6
@RG	ID:g1	SM:s1
@RG	ID:g2	SM:s2	LB:l
@PG	ID:aln	PN:aligner
@PG	ID:sort	PN:sorter	PP:aln
@PG	ID:other	PN:x
@PG	ID:mark	PN:md	PP:sort
@PG	ID:samtools	PN:samtools	PP:mark	VN:1.25	CL:samtools reset --output-fmt bam -o /out/out-O-bam-long/files/o.x /data/small/reset/aln.sam
r1	77	*	0	0	*	*	0	0	ACGT	ABCD	RG:Z:g1	XS:i:0	X0:i:1
r1	141	*	0	0	*	*	0	0	CCGT	HGFE	RG:Z:g1	BQ:B:c,1,2
r2	4	*	0	0	*	*	0	0	NKMRY	)'%#!	RG:Z:g2	XA:Z:alt
r5	77	*	0	0	*	*	0	0	ACT	*	OQ:Z:III
r6	4	*	0	0	*	*	0	0	*	*	RG:Z:g2
r7	13	*	0	0	*	*	0	0	ACGT	0/.-	RG:Z:nosuch
r8	525	*	0	0	*	*	0	0	GT	II
