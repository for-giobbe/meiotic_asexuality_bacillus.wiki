Here are some one-liners I used throughout this project:
<br/><br/><br/>


* downsample a fastq file by 20%:

  ``seqtk sample read1.fa.gz 0.2 > sub1.fa``<br/><br/><br/>


* count number of homozygous, heterozygous in vcf:

  ``cat BGM.def.recode.vcf | awk -v OFS="\t" '$1 !~ "^#" {hom_ref = 0; hom_alt = 0; het = 0; unident = 0;for(i=10;i<=NF;i++) { if($i ~ /^0\/0/) hom_ref++ ; else if($i ~ /^1\/1/) hom_alt++;  else if($i ~ /^\.\/\./) unident++; else if($i ~ /^0\/1/ ||  /^1\/0/) het++; } print $1, hom_ref, hom_alt, het, unident}' | awk -F '\t' '{s+=$3} END {print s}'``<br/><br/><br/>

* print a file except the first line (header)

  ``tail -n +2 file``<br/><br/><br/>

* calculate mean of a column (no floats)

  ``awk '{ total += $2 } END { print total/NR }' file``<br/><br/><br/>

* sum elements of a column

  ``awk '{s+=$1} END {print s}' file``<br/><br/><br/>

* from interleaved to linearized fasta

  ``awk '/^>/ {printf("\n%s\n",$0);next; } { printf("%s",$0);}  END {printf("\n");}' < input.interleaved.fasta > output.oneliner.fasta``<br/><br/><br/>


* remove empty lines from file

  ``sed -i '/^[[:space:]]*$/d' file``<br/><br/><br/>

* extract sequences over 1000bp

  ``seqkit seq -m 1000 input.fasta > output.fasta``<br/><br/><br/>

* extract sequences from a multifasta on the basis of partial matches with a list

  ``seqkit grep -f list.lst input.fasta > output.fasta``<br/><br/><br/>

* extract 1st and 2nd codon position from each entry of a **linearized** multifasta

  ``while read line; do if echo $line | grep -qv ">"; then echo $line | sed "s/\(..\)./\1/g" >> 1+2.position.fasta; else echo $line >> 1+2.position.fasta; fi; done < input.oneliner.fasta``<br/><br/><br/>

* extract 3rd codon position from each entry of a **linearized** multifasta

  ``while read line; do if echo $line | grep -qv ">"; then echo $line | sed 's/.\{2\}\(.\)/\1/g' >> 3d.position.fasta; else echo $line >> 3d.position.fasta; fi; done < input.oneliner.fasta``<br/><br/><br/>

* calculate GC% for each entry of a multifasta

  ``infoseq -auto -pgc cds.fasta | awk -F " " '{print $1" "$7}' | awk -F ":" '{print $4}' | tail -n +2 > cds.gc``<br/><br/><br/>

* snakemake qsub cluster execution

  ``snakemake --jobs 180 -s snakefile_isoform --cluster-config cluster_config.json --cluster "qsub -P {cluster.project} -q {cluster.cue} -l {cluster.resources}" --use-conda``<br/><br/><br/>

* simple command qsub cluster execution

  ``qsub -P kl83 -q normal -l walltime=8:00:00,mem=15GB script.sh``<br/><br/><br/>

* best protein from Transdecoder

   ``grep ">" BRO.blastp_filtered_transcripts.pep.fasta | awk -F "." '{print $1}' | sort | uniq -d > 
   BRO.duplicate_transcripts.lst``<br/><br/><br/>

   ``grep ">" BRO.blastp_filtered_transcripts.pep.fasta | awk -F "." '{print $1}' | sort | uniq -u > 
   BRO.unique_transcripts.lst``<br/><br/><br/>

   ``for i in $(cat BRO.duplicate_transcripts.lst); 
   do grep $i BRO.blastp_filtered_transcripts.pep.ol.fasta > tmp.lst;  
   best_score=$(grep $i BRO.blastp_filtered_transcripts.pep.ol.fasta | awk -F "score=" '{print $2}' | awk -F '[, ]' '{print 
   $1}' | sort -rg | head -1 | tr -d "-"); 
   grep $best_score tmp.lst | sort -k5 | head -1 | awk -F " " '{print $1}' >> BRO.best_duplicates.lst ; 
   done; rm tmp.lst``<br/><br/>

   ``grep -A 1 -w -f BRO.unique_transcripts.lst BRO.blastp_filtered_transcripts.nuc.ol.fasta >> 
   BRO.blastp_filtered_transcripts.nuc.ol.nonredundant.fasta``<br/><br/>

   ``grep -A 1 -w -f BRO.best_duplicates.lst BRO.blastp_filtered_transcripts.nuc.ol.fasta >> 
   BRO.blastp_filtered_transcripts.nuc.ol.nonredundant.fasta``<br/><br/>

   ``grep -A 1 -w -f BGM.unique_transcripts.lst BGM.blastp_filtered_transcripts.pep.ol.fasta >> 
   BGM.blastp_filtered_transcripts.pep.ol.nonredundant.fasta
   grep -A 1 -w -f BGM.best_duplicates.lst BGM.blastp_filtered_transcripts.pep.ol.fasta >> 
   BGM.blastp_filtered_transcripts.pep.ol.nonredundant.fasta``<br/><br/>

* reformatting proteomes before orthology search

  ``while read line; do if echo $line | grep ">"; then newline=$(echo $line | awk '{print $1}'); echo $newline"_BAT" >> 
  BAT.ref.pep.fasta; else echo $line >> BAT.ref.pep.fasta; fi; done < 
  BAT.blastp_filtered_transcripts.pep.ol.nonredundant.fasta``<br/><br/><br/>

* count number of files for each folder

  ``for i in $(ls); do echo $i $(find $i -type f | wc -l); done | awk -F' ' '{sum+=$NF;} END{print sum;}'``<br/><br/><br/>

* JC corrected distance (5sp):

  ``for i in *.mafft.n.aln; do distmat -sequence $i -nucmethod 1 -outfile $i".distances"; done``<br/>
  ``for i in *distances; do sed '10q;d' $i | awk '{print $2}'; done > BRO-BGM.distances``<br/>
  ``for i in *distances; do sed '9q;d' $i | awk '{print $3}'; done > BAT-BGM.distances``<br/>
  ``for i in *distances; do sed '9q;d' $i | awk '{print $2}'; done > BAT-BRO.distances``<br/>
  ``for i in *distances; do sed '12q;d' $i | awk '{print $2}'; done > TGE-TPA.distances``<br/>

* JC corrected distance (4sp):

  ``for i in *.mafft.n.aln; do distmat -sequence $i -nucmethod 1 -outfile $i".distances"; done``<br/>
  ``for i in *distances; do sed '10q;d' $i | awk '{print $2}'; done > BRO-BGM.distances``<br/>
  ``for i in *distances; do sed '9q;d' $i | awk '{print $3}'; done > BAT-BGM.distances``<br/>
  ``for i in *distances; do sed '9q;d' $i | awk '{print $2}'; done > BAT-BRO.distances``<br/>
  ``for i in *distances; do sed '9q;d' $i | awk '{print $4}'; done > BAT-PHY.distances``<br/>
  ``for i in *distances; do sed '10q;d' $i | awk '{print $3}'; done > BRO-PHY.distances``<br/>
  ``for i in *distances; do sed '11q;d' $i | awk '{print $2}'; done > BGM-PHY.distances``<br/>

* trinity align_and_estimate_abundance:

  ``for i in $(ll ../raw_reads/*.gz | awk -F "/" '{print $3}' | awk -F "_" '{print $1"_"$2"_"$3"_"$4}' | sort -u);  do species=$(echo $i | awk -F "_" '{print $1}')  echo "../../Miniconda3_x86_64/opt/trinity-2.4.0/util/align_and_estimate_abundance.pl --seqType fq --left "../raw_reads/"$i"_1.fastq.gz" --right "../raw_reads/"$i"_2.fastq.gz" --transcripts $species".def.nuc.fa" --est_method RSEM  --aln_method bowtie2 --trinity_mode --output_dir $i --prep_reference"  done``<br/><br/><br/>

* reformat alignements for BASE:

  ``for i in *aln; do name=$(echo $i | awk -F "." '{print $1}'); echo $name; while read line; do if echo $line | grep ">"; then echo ">"$line | awk -F "_" '{print ">"$NF}' >> $name".ref.mafft.n.aln"; else echo $line >> $name".ref.mafft.n.aln"; fi; done < $i; done``<br/><br/><br/>


* extract UTRs & calculate GC:

  ``grep ">" BRO.blastp_filtered_transcripts.nuc.ol.nonredundant.fasta | awk '{print $1}' > BRO.unique.annotations``<br/>
``sed -i 's/>//g' BRO.unique.annotations``<br/>
``grep -wf BRO.unique.annotations BRO.final.raw.transdecoder.gff3 > BRO.unique.gff3``<br/>
``bedtools getfasta -fi BRO.fasta -bed BRO.unique.gff3 -split -name > BRO.features.fasta``<br/>
``grep -A 1 "five" BRO.features.fasta > BRO.five.utr.fasta``<br/>
``grep -A 1 "thre" BRO.features.fasta > BRO.thre.utr.fasta``<br/>
``sed -i 's/\:[0-9]*-[0-9]*//g' BRO.five.utr.fasta``<br/>
``sed -i 's/\:[0-9]*-[0-9]*//g' BRO.thre.utr.fasta``<br/>
``infoseq -auto -pgc BRO.thre.utr.fasta | awk -F " " '{print $1" "$7}' | awk -F ":" '{print $4}' | tail -n +2 > BRO.thre.utr.gc``<br/>
``infoseq -auto -pgc BRO.five.utr.fasta | awk -F " " '{print $1" "$7}' | awk -F ":" '{print $4}' | tail -n +2 > BRO.five.utr.gc``<br/>

 * compare padj:

  ``while read line; do OG=$(echo $line | awk '{print $NF}'); BGM_pval=$(echo $line | awk '{print $16}');bBGM_pval=$( printf '%.40f' $BGM_pval); BAT_pval=$(echo $line | awk '{print $8}'); bBAT_pval=$( printf '%.40f' $BAT_pval); if (( $(echo "$bBGM_pval > 0.005" | bc -l) )) && (( $(echo "$bBAT_pval < 0.005" | bc -l) )); then echo $OG; fi; done < orthogroups-de_with_m.tab``<br/><br/><br/>