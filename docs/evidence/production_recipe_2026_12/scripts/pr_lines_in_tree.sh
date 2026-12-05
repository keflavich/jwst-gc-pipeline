#!/bin/bash
# pr_lines_in_tree.sh TREE_REV: for each recipe PR, the added lines of its own code diff (base...head, jwst_gc_pipeline/ non-test .py),
# whitespace-trimmed, that do not occur as a whole line in the same file of TREE_REV.  Prints the count and up to 6 such lines per PR.
SCR=${SCR:?set SCR to the scratch directory}
T=$1; REPO=${REPO:-/blue/adamginsburg/adamginsburg/repos/jwst-gc-pipeline}; cd $REPO
W=$SCR/recipe8/lines_work; mkdir -p $W
tail -n +2 $SCR/recipe8/results/pr_bases.tsv | while IFS=$'\t' read -r n st dr base head sha mg title; do
  [ "$n" = 1414 ] && continue
  files=$(git diff --name-only origin/$base...origin/$head -- 'jwst_gc_pipeline/*.py' ':!*/tests/*')
  [ -z "$files" ] && { echo "#$n: no non-test code"; continue; }
  tot=0; miss=0; : >| $W/miss_$n
  for f in $files; do
    git diff -U0 origin/$base...origin/$head -- $f | grep '^+' | grep -v '^+++' | sed 's/^+//; s/^[[:space:]]*//; s/[[:space:]]*$//' | grep -v '^$' >| $W/add
    git show $T:$f 2>/dev/null | sed 's/^[[:space:]]*//; s/[[:space:]]*$//' >| $W/tree
    a=$(wc -l < $W/add); tot=$((tot+a))
    grep -vxF -f $W/tree $W/add | sed "s#^#  $f: #" >> $W/miss_$n
  done
  miss=$(wc -l < $W/miss_$n)
  echo "#$n: added code lines $tot, not in tree $miss"; head -6 $W/miss_$n | cut -c1-200
done
