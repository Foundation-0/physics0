# A sum of Hermitian squares for the CHSH guessing curve

The CHSH score bounds the probability that Eve can guess the outcome of Alice's first measurement. The bound follows from a single operator identity with rational coefficients. A two-qubit strategy attains it at every score from the local limit to the quantum maximum.

## 1. Algebra and guessing probability

Alice's measurements are self-adjoint involutions $a,b$, so $a^2=b^2=I$. Bob's are $c,d$, with $c^2=d^2=I$. Every Alice operator commutes with every Bob operator. Eve uses an orthogonal projector $E$ for her guess $+1$ and $I-E$ for her guess $-1$. Thus $g=2E-I$ is a self-adjoint involution commuting with both parties.

The rational algebra is the group algebra of $(C_2*C_2)\times(C_2*C_2)\times C_2$. Here $C_2$ is the group of order two and $*$ between groups denotes free product. A basis element is $w_Aw_Bg^e$, where $e\in\{0,1\}$ and $w_A,w_B$ are alternating words over $a,b$ and $c,d$, respectively. Either word may be empty. These are the unique group normal forms.

To multiply basis words, collect letters by party while keeping their order within each party. Cancel adjacent copies of the same involution until each word alternates, and add Eve's exponents modulo two. The adjoint reverses each local word and fixes $g$. Real scalar parameters commute with the algebra and are self-adjoint.

Write $\langle M\rangle$ for the expectation of $M$ in a normalised state. If $s=\langle S\rangle$ is the observed CHSH score, the score and success operators are

$$
S=a(c+d)+b(c-d),\qquad
\frac{I+a}{2}E+\frac{I-a}{2}(I-E)=\frac{I+ag}{2}.
$$

The equality follows by expanding and substituting $g=2E-I$. The device-independent guessing probability is the supremum of the success expectation over compatible state and measurement choices. The measurement labels and the score are the only input data for this optimisation. This device-independent framing follows Pironio et al. (2010) and Masanes, Pironio and Acín (2011).

A general binary effect $0\le F\le I$ for Eve gives the same scope. On the direct sum of two copies of the Hilbert space, let

$$
E_F=\begin{pmatrix}F & \sqrt{F(I-F)}\\
\sqrt{F(I-F)}& I-F\end{pmatrix}.
$$

The blocks commute, so multiplication gives $E_F^2=E_F=E_F^\dagger$. Put the state in the first summand and repeat Alice's and Bob's operators on both summands. Then $E_F$ commutes with both parties and has compression $F$. The same binary dilation can be applied to any party's effects, using a separate doubled space and leaving the other parties diagonal in that auxiliary coordinate.

## 2. The operator identity

Use $\tau$ for the tilt and reserve $t$ for the state parameter. Suppress the identity in expressions with scalar constants and set

$$
X=\frac{ab+ba}{2},\quad Y=\frac{cd+dc}{2},\quad
Z=\frac{ab-ba}{2},\quad W=\frac{cd-dc}{2},\quad
T=S+\tau ag,\quad u=\frac{\tau^2}{4},\quad R=\frac{T^2-4-\tau^2}{4}.
$$

The operators $X,Y$ are self-adjoint, and $[X,Y]=0$ since they act in different party factors. Conjugation by either Alice generator interchanges $ab$ and $ba$. Thus $X$ commutes with $a,b$. Conjugation by either Bob generator fixes $Y$ and changes the sign of $W$. In particular, $W$ anticommutes with $c,d$.

The products $(ab)(ba)$ and $(ba)(ab)$ are both $I$. Expanding the two squares therefore gives $X^2-Z^2=I$. Since $Z^\dagger=-Z$, this gives the positive factor

$$
I-X^2=-Z^2=Z^\dagger Z=-\tfrac14[a,b]^2.
$$

The same expansion on Bob's side gives $W^2=Y^2-I$. All these relations use the involutions and commutation across parties, with $ab$ and $ba$ kept distinct.

The square of $S$ has diagonal part $(c+d)^2+(c-d)^2=4I$. Its two cross products use $(c+d)(c-d)=-(cd-dc)$ and $(c-d)(c+d)=cd-dc$. Adding the tilt then gives

$$
\begin{aligned}
S^2 &=4I-[a,b][c,d]=4I-4ZW,\\
S(ag)+(ag)S&=2g\big[(c+d)+X(c-d)\big],\\
T^2&=S^2+\tau\big(S(ag)+(ag)S\big)+\tau^2 I.
\end{aligned}
$$

Set $H=(1+X)c+(1-X)d$. The displayed relations give $R=-ZW+(\tau/2)gH$. All Alice factors in this expression commute with each other and with Bob's factors. As $WH+HW=0$, the cross term in $R^2$ cancels. Expanding $H^2$ and using $cd+dc=2Y$ gives

$$
\begin{aligned}
H^2 &= 2(1+X^2)+2(1-X^2)Y,\\
R^2 &=(1-X^2)(1-Y^2)+2u\big[1+X^2+(1-X^2)Y\big].
\end{aligned}
$$

In $(1+u)^2-R^2$, the constant coefficient is $X^2+(1-X^2)Y^2$. The coefficient of $u$ is $-2X^2-2(1-X^2)Y$ and the coefficient of $u^2$ is $I$. Grouping these terms yields

$$
(1+u)^2-R^2=X^2(1-u)^2+(1-X^2)(Y-u)^2.
$$

Since $Z$ commutes with $Y$, the right side is $L^\dagger L+M^\dagger M$ with $L=(1-u)X$ and $M=Z(Y-u)$. The identity is formal over $\mathbb Q[u]$ once $R^2$ is expanded. The verifiers can build $R$ itself by adjoining $v$ with $v^2=u$ and taking $\tau=2v$.

At each fixed tilt the identity specialises to a decomposition of the tilted CHSH bound as a sum of squares, of the kind constructed by Bamps and Pironio (2015). Here it is proved once as a polynomial identity in the tilt, with rational coefficients, rather than separately at each point.

## 3. The full guessing bound

For any real $\tau$, the sum of squares implies $R^2\le (1+u)^2I$. The self-adjoint operator $R$ has spectrum in $[-1-u,1+u]$. It follows that

$$
T^2=4I+\tau^2 I+4R\le(8+2\tau^2)I,\qquad
s+\tau\langle ag\rangle\le\sqrt{8+2\tau^2}.
$$

The second inequality takes expectations of the first and applies the Cauchy-Schwarz inequality $\langle T\rangle^2\le\langle T^2\rangle$. In particular $s\le 2\sqrt 2$ at zero tilt. For $2\le s\le 2\sqrt2$ put $h=s/2$ and $x=\sqrt{2-h^2}$. If $x>0$, take $\tau=2x/h$. Because $h^2+x^2=2$ and $h>0$,

$$
s+\tau x=\frac{4}{h}=\sqrt{8+2\tau^2}.
$$

Subtracting $s$ and dividing by positive $\tau$ gives $\langle ag\rangle\le x$. At $s=2\sqrt2$, every $\tau>0$ gives

$$
\langle ag\rangle\le
\frac{\sqrt{8+2\tau^2}-\sqrt8}{\tau}
=\frac{2\tau}{\sqrt{8+2\tau^2}+\sqrt8}\longrightarrow 0.
$$

Thus on the entire interval,

$$
G(s)\le \frac{1+\sqrt{2-s^2/4}}{2}.
$$

The formal polynomial identity is specialised only after it has been proved. At any rational score in the interval, $x$ is an exact square root of the rational $2-s^2/4$, and the tilt is an exact rational multiple of $x$. This gives the bound even where the probability itself is irrational. There is no separate optimisation at each score.

## 4. Two-qubit equality

For $0\le t\le 1$, define

$$
|\psi_\theta\rangle=\frac{|00\rangle+t|11\rangle}{\sqrt{1+t^2}},\qquad
x=\cos 2\theta=\frac{1-t^2}{1+t^2},\quad
z=\sin 2\theta=\frac{2t}{1+t^2},\quad h=\sqrt{1+z^2},\qquad t=\tan\theta.
$$

These quantities satisfy $x^2+z^2=1$ by expanding $(1-t^2)^2+4t^2=(1+t^2)^2$. Let $Z_P=\operatorname{diag}(1,-1)$ and $X_P=\begin{psmallmatrix}0&1\\1&0\end{psmallmatrix}$ be Pauli matrices, with the subscript distinguishing them from the algebra elements in Section 2. The measurements are

$$
a=Z_P\otimes I_2,\quad b=X_P\otimes I_2,\quad
c=I_2\otimes(Z_P+zX_P)/h,\quad d=I_2\otimes(Z_P-zX_P)/h,\quad g=I_4.
$$

In the basis $(00,01,10,11)$, $a$ has diagonal $(1,1,-1,-1)$. The matrix $b$ interchanges $00$ with $10$ and $01$ with $11$. Both are real symmetric and square to $I_4$. The two Bob operators are block diagonal with two copies of the corresponding block

$$
\frac1h\begin{pmatrix}1&\pm z\\\pm z&-1\end{pmatrix}.
$$

Each block squares to $(1+z^2)I_2/h^2=I_2$. The two parties commute by the tensor product rule, and $g$ is the identity. Both verifiers check the full four-dimensional matrices. This state and measurement family is the standard optimal strategy for tilted CHSH, associated with Acín, Massar and Pironio (2012) and with Bamps and Pironio (2015).

On the state, $Z_P\otimes Z_P$ fixes both occupied basis vectors and $X_P\otimes X_P$ exchanges them. Their expectations are $1$ and $2t/(1+t^2)=z$. The $a$ expectation is $(1-t^2)/(1+t^2)=x$. Consequently

$$
\langle S\rangle=\frac{2}{h}(1+z^2)=2h,\qquad
\langle ag\rangle=x,\qquad G(2h)=\frac{1+x}{2}.
$$

One can see saturation at the operator level. At $\tau=2x/h$, the restriction of $hT$ to the span of $|00\rangle,|11\rangle$ is

$$
2\begin{pmatrix}1+x&z\\z&1-x\end{pmatrix}.
$$

Acting on $(1,t)^\mathsf T$ gives $4(1,t)^\mathsf T$ because $1+x+zt=2$ and $z+(1-x)t=2t$. Thus $T|\psi_\theta\rangle=(4/h)|\psi_\theta\rangle$. The same relations hold at $t=0$ and $t=1$.

Every score in the interval is realised by taking $t^2=(1-x)/(1+x)$ with $x=\sqrt{2-(s/2)^2}$. If the data give a lower bound $s\ge s_0$ in this interval, the guessing bound decreases with $s$ and is attained by the strategy at $s=s_0$. The equality strategy can take Eve's guess to be constant because only the Bell score is fixed.

### Rational points and the replay table

The circle $x^2+h^2=2$ has the rational point $(1,1)$. Put $h=1+k(1-x)$ and substitute into that circle. The second intersection is

$$
x=\frac{k^2+2k-1}{1+k^2},\qquad h=\frac{1+2k-k^2}{1+k^2}.
$$

Rational $k$ with $\sqrt2-1<k\le1$ gives a dense family of rational $(s,G(s))$ points. The matrix entries use $t=\sqrt{(1-x)/(1+x)}$ and $z=2t/(1+t^2)$, so they lie in a single real quadratic field whenever $t$ is irrational. The square root used to normalise the state cancels from expectations. For rational $t$, the pair $(x,z)$ is rational and the same checks use at most the quadratic field generated by $h$.

| $t^2$ | $x$ | $h$ | $s$ | $G(s)$ |
|---:|---:|---:|---:|---:|
| $0$ | $1$ | $1$ | $2$ | $1$ |
| $5/12$ | $7/17$ | $23/17$ | $46/17$ | $12/17$ |
| $2/3$ | $1/5$ | $7/5$ | $14/5$ | $3/5$ |
| $14/15$ | $1/29$ | $41/29$ | $82/29$ | $15/29$ |
| $3/10$ | $7/13$ | $17/13$ | $34/13$ | $10/13$ |
| $1$ | $0$ | $\sqrt2$ | $2\sqrt2$ | $1/2$ |
| $1/9$ | $4/5$ | $\sqrt{34}/5$ | $2\sqrt{34}/5$ | $9/10$ |
| $1/4$ | $3/5$ | $\sqrt{41}/5$ | $2\sqrt{41}/5$ | $4/5$ |
| $9/16$ | $7/25$ | $\sqrt{1201}/25$ | $2\sqrt{1201}/25$ | $16/25$ |

## 5. Hardy restrictions and zero Gram entries

If $C=C^\dagger=C^2$ and $\langle\psi|C|\psi\rangle=0$, then

$$
\|C\psi\|^2=\langle\psi|C^\dagger C|\psi\rangle=\langle\psi|C|\psi\rangle=0.
$$

Hence $C\psi=0$. For a mixed state $\rho$, the same calculation with the squared Hilbert-Schmidt norm of $C\rho^{1/2}$ shows that $C$ kills the support of $\rho$. In a pure-state Gram matrix with entries $\langle U\psi,V\psi\rangle$, a word of the form $U=WC$ gives a zero row and column. Also, $\langle\psi|FC|\psi\rangle=\langle\psi|CF|\psi\rangle=0$ for any polynomial $F$.

The projector condition matters. For $C=\operatorname{diag}(1,-1)$ and $\psi=(1,1)^\mathsf T/\sqrt2$, the mean vanishes while $\|C\psi\|=1$.

In a truncated moment matrix of the hierarchy of Navascués, Pironio and Acín (2008), the same zero-row argument applies if the row is present and its diagonal is identified with the zero projector expectation by the relations at that level. Longer words require their own valid moment relations.

For the Hardy example (Hardy, 1993), let $A_i,B_j$ be the projectors for outcome $0$ on Alice's and Bob's settings $i,j$. The forbidden event projectors and the success projector are

$$
C_1=A_0(I-B_1),\quad C_2=(I-A_1)B_0,\quad C_3=A_1B_1,\qquad P=A_0B_0.
$$

Each event is a product of commuting local projectors. For $A_0,B_0$ use $|+\rangle\langle+|$ on the indicated party, where $|+\rangle=(|0\rangle+|1\rangle)/\sqrt2$. For $A_1,B_1$ use $|0\rangle\langle0|$. Take $\phi=(0,1,1,-1)^\mathsf T/\sqrt3$ in the same basis as above.

The forbidden projectors have ranges spanned by $|+1\rangle$, $|1+\rangle$ and $|00\rangle$, respectively. Their overlaps with $\phi$ vanish through $1-1$, $1-1$ and $0$, respectively.

The success vector $|++\rangle$ has overlap $1/(2\sqrt3)$, so $\langle P\rangle=1/12$. The replay multiplies rational projectors into the unnormalised column and checks zero cross terms on both sides against seven example operators, including $A_0A_1$.

## 6. Independent exact checks and scope

The first verifier multiplies sparse rational coefficients in the reduced-word basis. It checks both the factored identity and the Hermitian squares, then uses pairs of rationals to multiply matrices over $\mathbb Q(\sqrt D)$. It divides the unnormalised state expectation by the exact squared norm. Its checks remain active under interpreter optimisation.

The second verifier uses Laurent polynomials, which permit negative powers of an invertible variable. For one party, let $a$ be the swap matrix and let $ab=\operatorname{diag}(p,p^{-1})$. Then $b=a\operatorname{diag}(p,p^{-1})$ is an involution. Bob uses the same construction with an independent variable $q$, and the two matrix pairs are tensored.

For faithfulness, write the group basis as $(ab)^m a^\epsilon(cd)^n c^\delta g^e$ with $m,n\in\mathbb Z$ and $\epsilon,\delta,e\in\{0,1\}$. On the first tensor basis column, the pair $(\epsilon,\delta)$ selects one of four rows. Within a row, distinct $(m,n)$ produce distinct Laurent monomials.

Evaluating $g$ at both $+1$ and $-1$ separates the two Eve coefficients by their sum and difference. The tilt substitution $u=v^2$ is injective on $\mathbb Q[u]$.

For the state checks, the second verifier works with $hc,hd$ and keeps track of their scale. When $t$ is irrational it rescales Bob's second basis vector by $t$. In those coordinates the off-diagonal entries of $zX_P$ become $zt=2t^2/(1+t^2)$ and $z/t=2/(1+t^2)$. It uses the metric $I_2\otimes\operatorname{diag}(1,t^2)$ to compute the adjoints and state expectations. All entries used in that calculation are rational.

Operator rows in `CERTIFICATES.json` store degree in $u$, parity in $v$, Alice's word, Bob's word, Eve's exponent and a rational coefficient. The oracle maps each row into its Laurent matrices at both Eve signs. Curve rows store $t^2$, $h^2$, the field radicand, the bias, the two rational coordinates of the CHSH score and the guessing probability.

The curve is the established bound for guessing one outcome at a specified input using the CHSH score alone (Masanes, Pironio and Acín, 2011; Acín, Massar and Pironio, 2012). The certificate concerns the full operator algebra. A claim about the degree available in a particular finite moment relaxation would require a separate proof.

The Hardy calculation checks the structural zero terms and exhibits a positive success probability.

The bound, the equality family and the Hardy example are known results, cited where they are used. What is new here is the single operator identity with rational coefficients, proved once in the tilt parameter, and its exact replay by two independent verifiers.

## References

- Pironio et al. (2010) derived the CHSH randomness bound and demonstrated certified randomness experimentally. [Random numbers certified by Bell's theorem](https://doi.org/10.1038/nature09008)

- Masanes, Pironio and Acín (2011) give the CHSH guess bound with quantum side information in a device-independent security proof. [Secure device-independent quantum key distribution with causally independent measurement devices](https://arxiv.org/abs/1009.1567)

- Acín, Massar and Pironio (2012) analyse the trade-off between local guessing and Bell violation, including the CHSH curve and tilted operators. [Randomness versus nonlocality and entanglement](https://doi.org/10.1103/PhysRevLett.108.100402)

- Bamps and Pironio (2015) give explicit sums of squares for tilted CHSH operators. [Sum-of-squares decompositions for a family of CHSH-like inequalities and their application to self-testing](https://arxiv.org/abs/1504.06960)

- Navascués, Pironio and Acín (2008) develop the hierarchy of moment relaxations for quantum correlations. Each relaxation tests positivity of a matrix of expectations of operator products. [A convergent hierarchy of semidefinite programs characterizing the set of quantum correlations](https://doi.org/10.1088/1367-2630/10/7/073013)

- Hardy (1993) gives the two-particle nonlocality argument from forbidden events and a positive success event. [Nonlocality for two particles without inequalities for almost all entangled states](https://doi.org/10.1103/PhysRevLett.71.1665)
