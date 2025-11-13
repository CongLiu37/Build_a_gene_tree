#!/bin/bash
#SBATCH --partition=compute
#SBATCH --job-name=sandbox
#SBATCH --output=sandbox.o%j
#SBATCH --error=sandbox.e%j
#SBATCH --time=10:00:00
#SBATCH --mem=60G
#SBATCH --ntasks=1 
#SBATCH --cpus-per-task=64
#SBATCH --mail-type=END,FAIL


module load bioinfo-ugrp-modules
module load DebianMed/13.0-1
module load mafft/7.505-1
module load pal2nal/14.1-3
module load Other/seqkit/2.10.0
module load Other/iqtree/2.2.2.5
module load Other/astral/5.7.8

cd ~/sanbox

OGs=`ls *.faa | sed 's/.faa//'`

for OG in ${OGs}
do
	mafft --auto --thread 5 ${OG}.faa > ${OG}.faa_mafft
	pal2nal.pl ${OG}.faa_mafft ${OG}.fna -output fasta -codontable 1 > ${OG}.fna_pal2nal
	cat ${OG}.fna_pal2nal | 
		seqkit fx2tab | awk '{
	split($2, chars, "")
        newseq = ""
        for (i=1; i<=length($2); i++) {
		if (i % 3 != 0) newseq = newseq chars[i]
		}
		print $1 "\t" newseq
	}' | seqkit tab2fx > ${OG}.fna_pal2nal_minus3
done

seqkit concat *.faa_mafft > faa_mafft_spuermat
iqtree -s faa_mafft_spuermat --prefix faa_mafft_spuermat -T AUTO -B 1000 --msub nuclear
seqkit concat *.fna_pal2nal > fna_pal2nal_spuermat
iqtree -s fna_pal2nal_spuermat --prefix fna_pal2nal_spuermat -T AUTO -B 1000 --msub GTR
seqkit concat *.fna_pal2nal_minus3 > fna_pal2nal_minus3_supermat
iqtree -s fna_pal2nal_minus3_supermat --prefix fna_pal2nal_minus3_supermat -T AUTO -B 1000 --msub GTR


OGs=`ls *.faa | sed 's/.faa//'`
for OG in ${OGs}
do
iqtree -s ${OG}.faa_mafft --prefix ${OG}.faa_mafft -T AUTO -B 1000 --msub nuclear
iqtree -s ${OG}.fna_pal2nal --prefix ${OG}.fna_pal2nal -T AUTO -B 1000 --msub GTR
iqtree -s ${OG}.fna_pal2nal_minus3 --prefix ${OG}.fna_pal2nal_minus3 -T AUTO -B 1000 --msub GTR
done

cat HOG*.faa_mafft.treefile > faa_mafft.trees
astral -t 64 -i faa_mafft.trees -o faa_mafft_spuertree
cat HOG*.fna_pal2nal.treefile > fna_pal2nal.trees
astral -t 64 -i fna_pal2nal.trees > fna_pal2nal_supertree
cat HOG*.fna_pal2nal_minus3.treefile > fna_pal2nal_minus3.trees
astral -t 64 -i fna_pal2nal_minus3.trees > fna_pal2nal_minus3_supertree
