import sys
import pysam
import csv

def infer_fixed_snps(vcf_path, meta_path, output_path, min_dp=5):
    samples = {'ZAL3a_hom': [], 'Hetero': []}
    
    print("Loading metadata...")
    with open(meta_path, 'r') as f:
        reader = csv.DictReader(f, delimiter='\t') 
        for row in reader:
            if row['Genotype'] == 'ZAL3a_hom':
                samples['ZAL3a_hom'].append(row['Sample'])
            elif row['Genotype'] == 'Hetero':
                samples['Hetero'].append(row['Sample'])

    print(f"Found {len(samples['ZAL3a_hom'])} ZAL3a-homozygotes and {len(samples['Hetero'])} Heterozygotes.")

    vcf_in = pysam.VariantFile(vcf_path)
    
    header = pysam.VariantHeader()
    for contig in vcf_in.header.contigs.values():
        header.contigs.add(contig.name, length=contig.length)
    for filt in vcf_in.header.filters.values():
        header.filters.add(filt.name, number=filt.number, type=filt.type, description=filt.description)
    
    header.add_line('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    header.add_sample("ZAL3_genome") 
    header.add_sample("ZAL3a_genome")
    
    vcf_out = pysam.VariantFile(output_path, 'w', header=header)

    count = 0
    for record in vcf_in:
        # Strict filter: Must be a biallelic SNP
        if len(record.alleles) != 2: continue 
        if len(record.ref) > 1 or len(record.alts[0]) > 1: continue

        def get_group_alleles(sample_list):
            alleles_found = set()
            valid_samples = 0
            for s in sample_list:
                call = record.samples[s]
                if call.get('DP') is not None and call['DP'] >= min_dp and None not in call.allele_indices:
                    valid_samples += 1
                    alleles_found.update(call.allele_indices)
            return alleles_found, valid_samples

        zal3a_alleles, zal3a_count = get_group_alleles(samples['ZAL3a_hom'])
        hetero_alleles, hetero_count = get_group_alleles(samples['Hetero'])

        if zal3a_count == 0 or hetero_count == 0: continue

        if len(zal3a_alleles) != 1: 
            continue 
        
        allele_3a = list(zal3a_alleles)[0] 

        if len(hetero_alleles) != 2:
            continue 
        
        if allele_3a not in hetero_alleles:
            continue 

        allele_3_set = hetero_alleles - {allele_3a}
        allele_3 = list(allele_3_set)[0]

        new_rec = vcf_out.new_record(
            contig=record.chrom, 
            start=record.start, 
            stop=record.stop, 
            alleles=record.alleles
        )
        
        new_rec.samples['ZAL3_genome']['GT'] = (allele_3, allele_3)
        new_rec.samples['ZAL3a_genome']['GT'] = (allele_3a, allele_3a)
        
        new_rec.samples['ZAL3_genome'].phased = True
        new_rec.samples['ZAL3a_genome'].phased = True

        vcf_out.write(new_rec)
        count += 1

    print(f"Done. Inferred {count} fixed sites. Saved to {output_path}")

if __name__ == "__main__":
    # Usage: python infer_fixed_snps.py input.vcf.gz metadata.txt output_fixed.vcf
    infer_fixed_snps(sys.argv[1], sys.argv[2], sys.argv[3])
