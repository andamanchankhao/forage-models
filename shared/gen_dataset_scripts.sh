#!/bin/sh
# Generate the JUN_TUB, DEC_AFB and JUN_AFB module scripts from the DEC_TUB reference.
# Usage (from the project root): sh shared/gen_dataset_scripts.sh [outdir]
# Only the dataset name, period, response, label, input file and axis labels differ.
OUTDIR=${1:-}
for DS in JUN_TUB DEC_AFB JUN_AFB; do
  P=${DS%_*}; R=${DS#*_}
  p=$(echo $P | tr 'A-Z' 'a-z')
  if [ "$R" = AFB ]; then RESP=available; FILE=forage; else RESP=biomass; FILE=understory; fi
  for M in Module_A Module_B Module_C; do
    SRC=DEC_TUB/scripts/DEC_TUB_$M.R
    DST=${OUTDIR:-$DS/scripts}/${DS}_$M.R
    sed -e "s/DEC_TUB/$DS/g" -e "s/DEC-TUB/$P-$R/g" \
        -e "s/^PERIOD <- 'DEC'/PERIOD <- '$P'/" \
        -e "s/^RESPONSE <- 'biomass'/RESPONSE <- '$RESP'/" \
        -e "s/^LABEL <- 'TUB'/LABEL <- '$R'/" \
        -e "s#input/dec_understory.csv#input/${p}_$FILE.csv#" \
        -e "s/Observed TUB/Observed $R/g" -e "s/predicted TUB/predicted $R/g" \
        -e "s/fitted TUB/fitted $R/g" \
        $SRC > $DST
  done
done
