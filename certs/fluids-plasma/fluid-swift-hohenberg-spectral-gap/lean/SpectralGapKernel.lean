import Init

def poly (d y u v t : Nat) := y*d*d + t*(u*d + v*t)

theorem ball {d y u v r t s : Nat}
    (ht : t ≤ r) (hs : s*(d*d) ≤ poly d y u v t)
    (hp : poly d y u v r < r*(d*d)) : s < r := by
  have mono : poly d y u v t ≤ poly d y u v r :=
    Nat.add_le_add_left (Nat.mul_le_mul ht
      (Nat.add_le_add_left (Nat.mul_le_mul_left v ht) _)) _
  exact Nat.lt_of_not_le fun h =>
    Nat.not_le_of_lt hp (Nat.le_trans (Nat.mul_le_mul_right _ h)
      (Nat.le_trans hs mono))

theorem rate {d y u v r : Nat}
    (hp : poly d y u v r < r*(d*d)) : u*d + v*r < d*d :=
  Nat.lt_of_not_le fun h => Nat.not_le_of_lt hp
    (Nat.le_trans (Nat.mul_le_mul_left r h) (Nat.le_add_left _ _))

theorem temple {lo a m l g b w : Nat}
    (hm : lo+a ≤ m) (he : m ≤ l+g) (ht : g*b ≤ w)
    (hc : w < a*b) : lo < l := by
  have hg : g < a := Nat.lt_of_not_le fun h =>
    Nat.not_le_of_lt hc (Nat.le_trans (Nat.mul_le_mul_right b h) ht)
  exact Nat.lt_of_not_le fun h =>
    Nat.not_le_of_lt (Nat.add_lt_add_left hg lo)
      (Nat.le_trans hm (Nat.le_trans he (Nat.add_le_add_right h g)))

theorem gap {e u v o : Nat} (h : e ≤ u) (k : v ≤ o) (p : u < v) : e < o :=
  Nat.lt_of_le_of_lt h (Nat.lt_of_lt_of_le p k)

theorem radius : poly 600 2 120 9600 3 < 3*(600*600) := by
  decide +kernel

def D : Nat := 10^200
def E : Nat := 662808119231542064333630054965402163568930987286109241428446979947207279804774007855111763917804751450451274553583224174202748637654259863997264781315233924759759283687406346487774374544553298814894400
def O : Nat := 662808119231544784267107103080012489414126281135839460656811746523362680742584721454873480766210373997474496686495036911739709354054312706078273177483339688780678534358871316638490941361539530634449770

theorem numeric :
    100*(E+1) < 100*O ∧ 100*(O+1) < 7*(100*D) ∧
    100*D < 1*(5*(100*D)) := by
  decide +kernel

#print axioms ball
#print axioms rate
#print axioms temple
#print axioms gap
#print axioms radius
#print axioms numeric
