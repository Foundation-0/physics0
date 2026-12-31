#!/bin/bash
# usage: dev/check_controls.sh [Tag ...]     run from the lean directory after `lake build`
# For each certificate: (1) the axioms of the headline theorems are at most propext, Classical.choice, Quot.sound;
# (2) dev/Neg<Tag>.lean compiles, so the kernel evaluates every corrupted statement to `false`;
# (3) the same file with `= false` turned into `= true` must fail to compile, with one error for each theorem.
# In (3) the checker functions are made irreducible for the elaborator, which otherwise re-evaluates a failed statement outside the
# kernel to explain the failure and runs out of memory. The kernel ignores this attribute, so its verdict is the same;
# the certified comparison `pos_claim` is added to the file and must still compile.
# One theorem at a time (-j1, no asynchronous elaboration), which keeps the memory below 8 GiB.
cd "$(dirname "$0")/.." || exit 2
W=.lake/controls; mkdir -p $W; bad=0
for t in ${@:-TpM15 Tp0New TpM14 TpP15}; do
  lake env lean -j1 -DElab.async=false dev/Axioms$t.lean > $W/$t.ax 2>&1; r=$?
  n=$(grep -c "depends on axioms" $W/$t.ax)
  x=$(tr '\n' ' ' < $W/$t.ax | grep -oE "depends on axioms: \[[^]]*\]" | sed 's/.*\[//; s/\]//' | tr ',' '\n' | tr -d ' ' | sort -u | tr '\n' ' ')
  o=ok; { [ $r = 0 ] && [ "$n" = 4 ] && [ -z "$(echo $x | tr ' ' '\n' | grep -vxE 'propext|Classical.choice|Quot.sound')" ]; } || { o=BAD; bad=1; }
  echo "$o  $t  axioms: rc=$r, $n theorems, union: $x"
  k=$(grep -c "^theorem neg_" dev/Neg$t.lean)
  lake env lean -j1 -DElab.async=false dev/Neg$t.lean > $W/$t.neg 2>&1; r=$?
  o=ok; { [ $r = 0 ] && ! grep -q "error" $W/$t.neg; } || { o=BAD; bad=1; }
  echo "$o  $t  $k corrupted statements evaluate to false: rc=$r"
  sed -e 's/ = false := by decide/ = true := by decide/' -e '/^#print/d' -e 's/^open Hubbard .*/&\nattribute [local irreducible] final step Cert.xsh wloop/' dev/Neg$t.lean > $W/Flip$t.lean
  grep '^theorem last ' $t/Run/Static.lean | sed -e 's/^theorem last/theorem pos_claim/' -e 's/Data\.//g' >> $W/Flip$t.lean
  c=$(grep -n '^theorem pos_claim' $W/Flip$t.lean | cut -d: -f1)
  lake env lean -j1 -DElab.async=false $W/Flip$t.lean > $W/$t.flip 2>&1; r=$?; e=$(grep -c "error" $W/$t.flip)
  o=ok; { [ $r != 0 ] && [ "$e" = "$k" ] && [ "$k" -ge 6 ] && [ -n "$c" ] && ! grep -q "Flip$t.lean:$c:" $W/$t.flip; } || { o=BAD; bad=1; }
  echo "$o  $t  the same statements claimed true fail to compile: rc=$r, $e errors for $k theorems; the true final comparison in the same file compiles"
done
exit $bad
