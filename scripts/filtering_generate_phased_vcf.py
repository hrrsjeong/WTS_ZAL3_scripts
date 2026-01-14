import sys
import pysam
import argparse
from math import log10

def generate_phased_vcf(ref_path, zal3a_hom_bams, hetero_zal3_bams, hetero_zal3a_bams, output_vcf, min_qual=20, min_dp=3):
    
    ref_fasta = pysam.FastaFile(ref_path)
    
    bam_inputs = []
    
    for bam_file in zal3a_hom_bams:
        sample_name = bam_file.split('/')[-1].replace('.bam', '')
        bam_inputs.append({
            'file': pysam.AlignmentFile(bam_file, "rb"),
            'name': sample_name,
            'ploidy': 2,
            'group': 'ZAL3a_Hom'
        })

    for bam_file in hetero_zal3_bams:
        sample_name = bam_file.split('/')[-1].replace('.bam', '') + "_ZAL3_Hap"
        bam_inputs.append({
            'file': pysam.AlignmentFile(bam_file, "rb"),
            'name': sample_name,
            'ploidy': 1,
            'group': 'Hetero_ZAL3'
        })

    for bam_file in hetero_zal3a_bams:
        sample_name = bam_file.split('/')[-1].replace('.bam', '') + "_ZAL3a_Hap"
        bam_inputs.append({
            'file': pysam.AlignmentFile(bam_file, "rb"),
            'name': sample_name,
            'ploidy': 1,
            'group': 'Hetero_ZAL3a'
        })

    header = pysam.VariantHeader()
    first_bam = bam_inputs[0]['file']
    for contig in first_bam.header.contigs.values():
        header.contigs.add(contig.name, length=contig.length)
    
    header.add_line('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    header.add_line('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read Depth">')
    
    for b in bam_inputs:
        header.add_sample(b['name'])

    vcf_out = pysam.VariantFile(output_vcf, 'w', header=header)

    print(f"Generating VCF. Processing {len(bam_inputs)} BAM inputs...")

    for chrom in first_bam.references:
        if chrom not in ref_fasta.references: continue
        
        chrom_len = first_bam.get_reference_length(chrom)
        ref_seq = ref_fasta.fetch(chrom).upper()

        for pos in range(chrom_len):
            ref_base = ref_seq[pos]
            
            if ref_base == 'N': continue

            site_data = []
            alt_alleles = set()
            total_depth = 0
            
            for b in bam_inputs:
                bases = []
                for pileupcolumn in b['file'].pileup(chrom, pos, pos+1, truncate=True):
                    for pileupread in pileupcolumn.pileups:
                        if not pileupread.is_del and not pileupread.is_refskip:
                            # Quality filter
                            if pileupread.alignment.query_qualities[pileupread.query_position] >= min_qual:
                                bases.append(pileupread.alignment.query_sequence[pileupread.query_position])
                
                called_base = None
                depth = len(bases)
                
                if depth >= min_dp:
                    counts = {base: bases.count(base) for base in set(bases)}
                    most_common = max(counts, key=counts.get)
                    
                    if b['ploidy'] == 1:
                        called_base = most_common
                        alt_alleles.add(called_base)
                    else:
                        sorted_bases = sorted(counts.items(), key=lambda item: item[1], reverse=True)
                        major_base = sorted_bases[0][0]
                        called_base = major_base
                        alt_alleles.add(major_base)
                        
                        if len(sorted_bases) > 1:
                            minor_base = sorted_bases[1][0]
                            if sorted_bases[1][1] / depth > 0.25:
                                # It's a hetero site in the ZAL3a Hom bird
                                alt_alleles.add(minor_base)
                                called_base = (major_base, minor_base)
                
                site_data.append({'depth': depth, 'call': called_base})
                total_depth += depth

            if total_depth == 0: continue
            
            if ref_base in alt_alleles:
                alt_alleles.remove(ref_base)
            
            if len(alt_alleles) == 0: continue # Invariant site

            alts_list = sorted(list(alt_alleles))
            allele_map = {ref_base: 0}
            for idx, alt in enumerate(alts_list):
                allele_map[alt] = idx + 1
            
            rec = vcf_out.new_record(
                contig=chrom, 
                start=pos, 
                stop=pos+1, 
                alleles=(ref_base, *alts_list)
            )
            
            for i, sample_data in enumerate(site_data):
                call = sample_data['call']
                sample_name = bam_inputs[i]['name']
                
                if call is None:
                    rec.samples[sample_name]['GT'] = (None, None) # ./.
                    rec.samples[sample_name]['DP'] = 0
                
                elif isinstance(call, str): # Haploid or Homozygous call
                    gt_idx = allele_map[call]
                    if bam_inputs[i]['ploidy'] == 1:
                        rec.samples[sample_name]['GT'] = (gt_idx,)
                    else:
                        rec.samples[sample_name]['GT'] = (gt_idx, gt_idx)
                    rec.samples[sample_name]['DP'] = sample_data['depth']
                    
                else: # Diploid Hetero call (tuple)
                    gt1 = allele_map[call[0]]
                    gt2 = allele_map[call[1]]
                    rec.samples[sample_name]['GT'] = (gt1, gt2)
                    rec.samples[sample_name]['DP'] = sample_data['depth']

            vcf_out.write(rec)

    print(f"Done. VCF saved to {output_vcf}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Call variants from Phased/Split BAMs")
    parser.add_argument("--ref", required=True, help="Masked Reference Fasta")
    parser.add_argument("--zal3a_hom", nargs='+', required=True, help="Original ZAL3a Homozygous BAMs")
    parser.add_argument("--het_zal3", nargs='+', required=True, help="Split ZAL3 BAMs from Heteros")
    parser.add_argument("--het_zal3a", nargs='+', required=True, help="Split ZAL3a BAMs from Heteros")
    parser.add_argument("--out", required=True, help="Output VCF")
    
    args = parser.parse_args()
    
    generate_phased_vcf(args.ref, args.zal3a_hom, args.het_zal3, args.het_zal3a, args.out)
