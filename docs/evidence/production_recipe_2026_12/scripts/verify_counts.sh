#!/bin/bash
# verify_counts.sh TREE_REV: for each PR with a nonzero pr_lines_in_tree count, which of its absent lines a LATER order-A PR's own diff
# removes (a '-' line, trimmed, same file).  Prints per PR: absent, removed-by-later (by PR), and the rest.
SCR=${SCR:?}
T=$1; REPO=${REPO:-/blue/adamginsburg/adamginsburg/repos/jwst-gc-pipeline}; cd $REPO
W=$SCR/recipe8/verify_work; mkdir -p $W
ORDER="1360 1361 1362 1364 1368 1369 1370 1372 1373 1374 1392 1375 1406 1367 1408 1365 1366 1371 1394 1395 1410 1411 1376 1413 1377"
declare -A BASE HEAD
while IFS=$'\t' read -r n st dr base head sha mg title; do BASE[$n]=$base; HEAD[$n]=$head; done < <(tail -n +2 $SCR/recipe8/results/pr_bases.tsv)
for n in 1360 1361 1364 1367 1370 1374 1375 1392 1376; do
  : >| $W/miss_$n
  for f in $(git diff --name-only origin/${BASE[$n]}...origin/${HEAD[$n]} -- 'jwst_gc_pipeline/*.py' ':!*/tests/*'); do
    git diff -U0 origin/${BASE[$n]}...origin/${HEAD[$n]} -- $f | grep '^+' | grep -v '^+++' | sed 's/^+//; s/^[[:space:]]*//; s/[[:space:]]*$//' | grep -v '^$' >| $W/add
    git show $T:$f 2>/dev/null | sed 's/^[[:space:]]*//; s/[[:space:]]*$//' >| $W/tree
    grep -vxF -f $W/tree $W/add | sed "s#^#$f\t#" >> $W/miss_$n
  done
  later=$(echo $ORDER | tr ' ' '\n' | sed -n "/^$n\$/,\$p" | tail -n +2)
  : >| $W/rm_$n
  for m in $later; do
    git diff -U0 origin/${BASE[$m]}...origin/${HEAD[$m]} -- 'jwst_gc_pipeline/*.py' ':!*/tests/*' | awk -v m=$m '/^\+\+\+ b\//{f=substr($0,7)} /^-/ && !/^---/{s=substr($0,2); gsub(/^[ \t]+|[ \t]+$/,"",s); if (s!="") print m"\t"f"\t"s}' >> $W/rm_$n
  done
  tot=$(wc -l < $W/miss_$n); bylater=""; rest=0
  : >| $W/rest_$n
  while IFS=$'\t' read -r f s; do
    who=$(awk -F'\t' -v f="$f" -v s="$s" '$2==f && $3==s {print $1; exit}' $W/rm_$n)
    if [ -n "$who" ]; then bylater="$bylater $who"; else rest=$((rest+1)); printf '%s\t%s\n' "$f" "$s" >> $W/rest_$n; fi
  done < $W/miss_$n
  echo "#$n absent $tot; removed by later PR: $(echo $bylater | tr ' ' '\n' | grep -v '^$' | sort | uniq -c | awk '{printf "#%s x%s ", $2, $1}'); rest $rest"
  sed 's/^/    /' $W/rest_$n | cut -c1-180
done
