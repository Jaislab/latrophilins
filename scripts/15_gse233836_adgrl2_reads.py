"""Align GSE233836 (mouse whole brain ONT, 6 vs 24 mo) reads to the Adgrl2 locus with minimap2 (mappy, splice preset);
report for each Adgrl2 read its genomic span, 5'-most position (gene is on - strand: max coordinate), exon chain.
Usage: fastq-dump --stdout SRR | python scripts/15_gse233836_adgrl2_reads.py <locus.fa> <out.tsv> <SRR>"""
import sys, mappy as mp
ref, out, srr = sys.argv[1:4]
OFF = 148508957 - 1
a = mp.Aligner(ref, preset="splice", k=14)
n = 0
with open(out, "w") as fo:
    fo.write("run\tread\tread_len\tstrand\tg_start\tg_end\tmapq\tq_aligned\tmatches\tblocks\n")
    it = iter(sys.stdin)
    for h in it:
        try:
            seq = next(it).strip(); next(it); next(it)
        except StopIteration:
            break
        n += 1
        for hit in a.map(seq):
            if hit.mapq < 20 or hit.mlen < 100 or (hit.q_en - hit.q_st) < 0.5 * len(seq): continue
            # reconstruct aligned blocks from cigar (N = intron)
            pos = hit.r_st; blocks = []; bs = pos
            for ln, op in hit.cigar:
                if op in (0, 2, 7, 8): pos += ln
                elif op == 3: blocks.append((bs + OFF + 1, pos + OFF)); pos += ln; bs = pos
            blocks.append((bs + OFF + 1, pos + OFF))
            fo.write(f"{srr}\t{h[1:].split()[0]}\t{len(seq)}\t{hit.strand}\t{hit.r_st+OFF+1}\t{hit.r_en+OFF}\t{hit.mapq}\t{hit.q_en-hit.q_st}\t{hit.mlen}\t{';'.join(f'{x}-{y}' for x,y in blocks)}\n")
            break
sys.stderr.write(f"{srr}: {n} reads scanned\n")
