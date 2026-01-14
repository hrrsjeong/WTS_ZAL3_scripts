import sys
import pysam
from Bio import SeqIO
from Bio.Seq import Seq

def mask_fixed_sites(vcf_path, ref_path, output_path):
    # 1. Load the fixed sites VCF
    # Store sites to mask in a dictionary: { 'chrom': set([pos1, pos2, ...]) }
    print(f"Loading fixed sites from {vcf_path}...")
    sites_to_mask = {}
    
    vcf_in = pysam.VariantFile(vcf_path)
    count = 0
    for record in vcf_in:
        chrom = record.chrom
        # VCF is 1-based, Python/Biopython strings are 0-based.
        # record.pos is 1-based. We need 0-based index.
        pos_0based = record.pos - 1
        
        if chrom not in sites_to_mask:
            sites_to_mask[chrom] = set()
        
        sites_to_mask[chrom].add(pos_0based)
        count += 1
    
    print(f"Loaded {count} sites to mask.")

    # 2. Process Reference FASTA
    print(f"Reading reference {ref_path} and masking...")
    
    # We use a generator to process one chromosome at a time to save memory
    def generate_masked_sequences():
        for record in SeqIO.parse(ref_path, "fasta"):
            if record.id in sites_to_mask:
                # Convert immutable Seq to mutable list
                seq_list = list(str(record.seq))
                masked_count = 0
                
                for pos in sites_to_mask[record.id]:
                    # Ensure position is within bounds (sanity check)
                    if pos < len(seq_list):
                        seq_list[pos] = 'N'
                        masked_count += 1
                
                # Convert back to Seq object
                record.seq = Seq("".join(seq_list))
                # print(f"Masked {masked_count} sites on {record.id}")
            
            yield record

    # 3. Write Output
    SeqIO.write(generate_masked_sequences(), output_path, "fasta")
    print(f"Done. Masked reference saved to {output_path}")

if __name__ == "__main__":
    # Usage: python mask_fixed_sites.py fixed_sites.vcf reference.fa masked_reference.fa
    if len(sys.argv) < 4:
        print("Usage: python mask_fixed_sites.py <input_vcf> <input_ref_fasta> <output_masked_fasta>")
        sys.exit(1)
        
    mask_fixed_sites(sys.argv[1], sys.argv[2], sys.argv[3])
