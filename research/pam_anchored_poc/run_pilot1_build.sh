#!/bin/bash
# 1-haplotype pilot indexes: measure the haplotype-diversity state multiplier
# (states/guide on 1 record vs the 5-record joint pilot index).
set -e
EXP=/moosefs/salehi/CRISPRapido_sxgc/experiments/movi_adapter_001
MB=/moosefs/salehi/CRISPRapido_sxgc/movi/build
cd $EXP
for rec in HG00097_hap1 HG00099_hap1 HG00099_hap2 HG01978_mat HG01978_pat; do
  fw=hprc-index/p1-$rec-fwd; rev=hprc-index/p1-$rec-rev
  rm -rf "$fw" "$rev"; mkdir -p "$fw" "$rev"
  python3 make_movi_ref.py tmp-pilot1/$rec.fa tmp-pilot1/$rec.subst.fa
  python3 make_movi_ref.py --reverse tmp-pilot1/$rec.fa tmp-pilot1/$rec.subst.rev.fa
  $MB/bin/movi-prepare-ref tmp-pilot1/$rec.subst.fa $fw/ref.fa fw fw > $fw/prepare.log 2>&1
  $MB/movi build --fasta $fw/ref.fa --index $fw --skip-prepare --type regular-thresholds > $fw/build.log 2>&1
  $MB/bin/movi-prepare-ref tmp-pilot1/$rec.subst.rev.fa $rev/ref.fa fw fw > $rev/prepare.log 2>&1
  $MB/movi build --fasta $rev/ref.fa --index $rev --skip-prepare --type regular-thresholds > $rev/build.log 2>&1
  # OwnSA via the poc cache (build once here so benchmark runs are warm)
  ./poc/poc_movi_bin $fw $rev tmp-pilot1/$rec.fa /tmp/s000.fa 5 2 0.75 GG 1 > /dev/null 2>&1 || true
  echo "$rec DONE"
done
touch logs/pilot1.done
