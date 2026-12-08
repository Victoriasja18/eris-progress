#!/bin/bash
# Runs eris (mine vs dimas) on the 3 EC958 assemblies, hops 3 and 20, then scores with erisval.
set -u
S=/private/tmp/claude-502/s/637184463173/scratchpad/cmp
V=/Users/victoriasjalimcopy/Documents/Practice/Eris/eris-validation
D=/Users/victoriasjalimcopy/Documents/Practice/Eris/data
asm() { case $1 in complete) echo $D/EC958_complete_genome.fasta;; simulated) echo $D/contigs_shovill_simulated.gfa;; real) echo $D/contigs_shovill_realfastq.gfa;; esac; }
rep() { [ $1 = simulated ] && echo "--replicons HG941718.1"; }
REF=$D/EC958_complete_genome.fasta
TRUTH=$D/ec958_IS_cds_relations.tsv

run_eris() {  # version type hops -> prints prefix of output files
  local v=$1 t=$2 h=$3 dir=$S/out/$1/$2/eris
  mkdir -p $dir
  # mine: -o makes folder h$h/ with h${h}_* inside; dimas: -o is a file prefix
  $S/venv_$v/bin/eris -i $(asm $t) -d $D/IS_n.mmi -o $dir/h$h --mode collapse --hops $h -c 0.30 -t 2 > $dir/h$h.log.txt 2>&1
  echo "done eris $v $t h$h exit=$?"
}

prefix() { [ $1 = mine ] && echo $S/out/$1/$2/eris/h$3/h$3 || echo $S/out/$1/$2/eris/h$3; }

for v in mine dimas; do for t in complete simulated real; do for h in 3 20; do
  run_eris $v $t $h &
done; done; wait; done

for v in mine dimas; do for t in complete simulated real; do
  p=$(prefix $v $t 3); r=$(prefix $v $t 20)
  (cd $V && uv run erisval score --report ${p}_report.tsv --cds ${p}_cds.fna \
     --assembly $(asm $t) --assembly-gff ${p}_assembly.gff \
     --reach-report ${r}_report.tsv --reach-cds ${r}_cds.fna \
     --reference $REF --truth $TRUTH --groups $S/src_$v/tests/isoform_groups.tsv $(rep $t) \
     --min-overlap 0.5 --near 150 --min-identity 0.99 --min-cds-coverage 0.8 \
     -o $S/out/$v/$t --label version=$v --label genome=EC958 --label assembly_type=$t 2> $S/out/$v/$t/score.log)
  echo "done score $v $t exit=$?"
done; done
