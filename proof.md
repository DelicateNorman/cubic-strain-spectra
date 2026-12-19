# Two unlabelled spectra in a cubic crystal

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal proposers. Research note for review, 19 December 2026 UTC.

## 1. A resolution question

Take a single transition at one species of site. A small calibrated uniaxial **strain** along $a$ shifts its energy linearly, by contraction of a symmetric response tensor with $aa^T/(a^Ta)$. Absorb the sign, amplitude and linewidth calibration into the tensor. Remove the isotropic shift. Model one full cubic orbit, with equal integrated strengths for symmetry copies and one common, known Lorentzian half-width. These assumptions specify an ideal inverse problem, not an assignment of an atomic structure.

Let $P$ be real symmetric, $\operatorname{tr}P=0$, $\|P\|_F\le1$. Let $G$ consist of the 24 proper signed permutation matrices. For $a=(1,1,1)$ or $(1,3,6)$ set
$$
 s_{a,g}(P)=\frac{a^TgPg^Ta}{a^Ta},\qquad
 L_a(P;z)=\frac1{24}\sum_{g\in G}
                  \frac{1}{1+(z-s_{a,g}(P))^2}.
$$
Repeated centers carry their full multiplicities. Only the **two profiles** are given; there is no matching of crystallographic labels within or between scans. Use
$$
 d(P,Q)=\min_{g\in G}\|P-gQg^T\|_F,\qquad
 E(P,Q)=\max_a\ \sup_{|z|\le2}|L_a(P;z)-L_a(Q;z)|.
$$

**Open.** Is there a finite constant $C$ such that
$$
                         d(P,Q)^9\le C E(P,Q)
$$
for all such pairs? A positive answer gives the best possible uniform inverse exponent $1/9$. A negative answer must defeat every finite $C$.

\newpage

# 2. Results and physical scope

* The two ideal profiles determine the tensor modulo $G$, even at coincident centers. We prove $d^{24}\le C_{24} E$ by an exact finite matching test and a polynomial root bound.
* On any region where $\max(\|P\|_F,\|Q\|_F)\ge\eta>0$, we obtain $d^8\le C_\eta E$. A violating sequence for the open inequality would have to approach the origin on both sides.
* We give inequivalent tensors $A,B$ with $E(hA,hB)$ of order $h^9$ and distance of order $h$, as $h\downarrow0$. Even the individual centers need not be close after dividing out $h$. No exponent larger than $1/9$ is possible.
* The profile error is equivalent up to constants to a finite polynomial discrepancy. We rule out higher-order cancellation in one opposite-diagonal family. We do not know whether a general pair or a curved approach to the zero tensor can do worse.

![](profiles.png){width=99%}

The ticks show the centers of the two [136] spectra in the example, staggered vertically for visibility. The right panel compares the profiles at a single detuning. The [111] profiles coincide exactly. The graphs illustrate the analytic construction in Sections 10–12.

Radkevich et al. [1, Eq. (34)] give the strain coupling and discuss orientational splitting of thorium-229 lines in calcium fluoride. McGuigan et al. [2] discuss [136] **stress** in silicon, motivating a low-symmetry axis. Uniaxial stress need not generate uniaxial strain. Here we prescribe the latter. No stress threshold, material parameters, unique defect chemistry or laboratory line resolution are assumed.

\newpage

# 3. A finite error metric

Fix a scan with $m$ centers $s_i\in[-1,1]$ of equal weight, including repeats. The bound follows from the Frobenius bound. Use $m=24$ for [136] and $m=4$ for [111], removing an automatic sixfold repetition proved below. Consider the **center moments**
$$
 M_j=m^{-1}\sum_i s_i^j,\qquad 1\le j\le m .
$$
These are not moments obtained by integrating the Lorentzian tails. Let $\Delta$ be the maximum difference in these numbers, over both scans and their indicated orders. There are fixed constants $0<c<C<\infty$ such that
$$
                       c\Delta\le E\le C\Delta .
$$

### Recovering moments from a bounded frequency window

For the two center lists in this scan write the difference of the profiles as $N(z)/D(z)$ with $D$ the product of all $2m$ quadratic denominators. Then $\deg D=4m$, it is monic with bounded coefficients, and $\deg N\le4m-2$. On the measured interval, $|N|\le 10^{2m}E$. By equivalence of norms in fixed dimension, or interpolation at $4m-1$ fixed distinct points, every numerator coefficient is $O(E)$. This argument makes no pole separation assumption.

Long division at infinity now bounds the difference of the coefficients of $z^{-2-j}$ by $O(E)$ for each $j\le m$: the recurrence for division has bounded multipliers and fixed length. For one center $s$, that coefficient is
$$
       \frac{(s+i)^{j+1}-(s-i)^{j+1}}{2i}
                 =(j+1)s^j+\text{lower powers}.
$$
This follows by splitting the two simple fractions at $s\pm i$. Averaging and proceeding in increasing order proves $\Delta\le C E$.

\newpage

# 4. The reverse bound and sorted centers

The coefficients of the monic polynomial $T(w)=\prod_i(w-s_i)$ are polynomials in the first $m$ moments by Newton's identities. They are therefore Lipschitz in those moments on the bounded domain. On $w=z\pm i$, $z$ real in the measurement window, $|T|\ge1$ and $T,T'$ are uniformly bounded. Since $T'/T$ sums the simple fractions, their difference at the two heights, with the appropriate factor $1/(2im)$, gives the profile. This proves $E\le C\Delta$ and the equivalence.

### Root matching

For lists $s_i,t_i$ of the same length $m$ write $T,U$ for their polynomials. If their coefficients differ by at most $\epsilon$, the sorted lists differ in sup norm by at most $C_m\epsilon^{1/m}$. For small $\epsilon>0$, take disks about the $s_i$ of common radius $R=A\epsilon^{1/m}$, with $A$ sufficiently large. On their union boundary $|T|\ge R^m$ while $|T-U|\le C_m'\epsilon$ because $|w|\le2$. Rouché's theorem gives the same number of roots with multiplicity in each component. One may slightly increase $R$ to avoid tangencies. Each component has diameter at most $2mR$, so a matching exists, and sorting on the real line cannot increase its maximum discrepancy. Large errors are handled by boundedness; zero error gives equal lists.

Near a fixed reference list with largest multiplicity $b$, the same argument gives exponent $1/b$. Group nearby roots into fixed clusters about the distinct reference values. On the small disk boundaries within each such cluster, all factors from other clusters are bounded away from zero. The factor from a size-$k$ cluster has modulus at least $R^k$ with $k\le b$. Use $R=A\epsilon^{1/b}$ with constants depending on the reference. This argument applies to **two moving lists**, not just perturbations against the reference itself.

\newpage

# 5. The crystal action

Write
$$
  p=(P_{11},P_{22},P_{33}),\qquad q=2(P_{23},P_{31},P_{12}).
$$
The cubic action permutes the indices of $p$ and $q$ together and changes the signs of $q$ with product of signs $+1$. Indeed axis signs $\epsilon_i$ induce the three pairwise products; every sign triple of product one arises. If necessary negate the whole spatial transformation to make it proper, without changing its conjugation action. Thus using the full cubic group would give the same law.

For [111] the scaled shifts $3s$ are
$$
      \sigma_1 q_1+\sigma_2 q_2+\sigma_3 q_3,\qquad
      \sigma_i=\pm1,\quad \sigma_1\sigma_2\sigma_3=1
$$
each repeated six times. This includes possible further coincidences. The second, third and fourth moments of this four-element list are
$$
     U=\sum q_i^2,\qquad 6q_1q_2q_3,\qquad 3U^2-2\sum q_i^4 .
$$
Hence the sorted squares are determined: their sum, sum of pair products and product are known. The signed product fixes the remaining parity unless an entry vanishes, when the missing sign can be chosen freely.

We may therefore compare two tensors with **the same** $q$, after one cubic transformation. Their diagonals $p,r$ are individually trace free, giving seven real coordinates
$$
                  X=(p_1,p_2,r_1,r_2,q_1,q_2,q_3).
$$
Equivalence in this chart is equality of the two multisets of pairs $(p_i,|q_i|)$ and $(r_i,|q_i|)$. The product constraint on signs is automatic because the $q$ vector is common. It is also a union of 24 linear subspaces defined by a permutation and even-parity signs. Both descriptions will be used.

\newpage

# 6. Exhausting all matchings

For [136] the 24 shifts multiplied by 46 are the values
$$
 a^2 p_1+b^2 p_2+c^2 p_3
 +sbc q_1+tca q_2+st ab q_3 ,
$$
for all permutations $(a,b,c)$ of $(1,3,6)$ and $s,t\in\{-1,1\}$. Use $r$ for the other tensor. The following finite lemma is proved by the supplied exact enumeration.

**Lemma.** Equality of the two 24-element multisets in this seven-dimensional chart forces cubic equivalence.

Start with a basis of the entire parameter space and all left and right linear forms. At each node all earlier paired forms agree on its subspace.

1. If $p=r$ identically there, stop with equivalence.
2. If the next left form equals some remaining right form identically there, cancel that pair. Duplicate values cause no difficulty since equal multisets remain equal on subtracting the same singleton.
3. Otherwise branch over **every** remaining right form and restrict to the kernel of the nonzero difference. Delete these two forms. Any solution lies on at least one branch, and the dimension falls by one.
4. In dimension one it suffices to check one nonzero generator against the full multisets. Nonzero rescaling preserves both equality of spectra and equivalence. The origin is always equivalent.
5. If all forms have been removed in higher dimension, verify containment in one of the equivalence subspaces. Finding such a containment suffices; no inference of equivalence is made just from having reached an empty list.

At a one-dimensional leaf we can first reject unequal diagonal squared norms. Indeed the average squared scaled shift has no mixed term by the signs. Its diagonal part is a positive constant times $\sum p_i^2$: the permutation average is symmetric quadratic on the trace-zero plane and not identically zero. The off-diagonal part is shared by both tensors. This rejection uses the **full** second moment.

\newpage

# 7. Arithmetic of the certificate

Let $B_1,\ldots,B_k$ be the current basis, and $a_j$ the difference form evaluated at $B_j$. For any $a_p\ne0$ replace the basis by
$$
             (a_p B_j-a_j B_p)/D,\qquad j\ne p ,
$$
where $D$ is the preceding nonzero pivot (initially one). These vectors are independent by their coefficients at the old nonpivot basis positions. They span the desired kernel. The division controls growth: it is a common nonzero scaling, checked to be exact at every use. No modular inference about real rank is required.

The primary calculation, **inject.cpp**, stores the basis in the seven tensor coordinates, takes the first nonzero pivot and tests equivalence by 24 sets of linear equations. Numbers of visits with 7 through 2 free coordinates are
$$
          1,\quad24,\quad552,\quad12122,\quad253491,\quad5027651.
$$
There were 520339 cancellations. Of 94118252 generator checks, 3339723 matched the full spectra and all of these were equivalent. These count branches, not distinct subspaces.

The independent **replay.cpp** uses diagonal coordinates $(u,v-u,-v)$ on each side and signs on the spatial direction. It transforms a table of 48 shifts and nine tensor entries, takes the last nonzero pivot, pairs in a different order and uses the sorted pairs of Section 5 for lines. It made 5873622 node visits and 89653909 generator checks with 2295390 full matches, all equivalent. The two traversals are not expected to have the same branch counts.

Both programs used signed-integer overflow and undefined-behavior trapping with 64- and 128-bit arithmetic and checked narrowing where needed. See the reproduction guide. Both finished with no exception and no indeterminate case. The conclusion covers arbitrary real entries, including tensors with stabilizers, because no sampling of the unknowns occurs.

\newpage

# 8. From resolved lines to tensor distance

Let $S(P)$ concatenate the two sorted lists of centers. Sections 5–7 prove injectivity modulo $G$. It follows from the sorted coorbit theorem of Balan and Tsoukanis [3, Theorem 1.4] that
$$
                   d(P,Q)\le C\|S(P)-S(Q)\|_\infty .
$$
Here the windows are the trace-free parts of $aa^T/(a^Ta)$, in the real trace-free symmetric space with Frobenius inner product. We include a short direct proof.

For each choice of two matching permutations, let $A(P,Q)$ consist of all matched differences. This is linear. Its kernel is contained in the union of the 24 subspaces $P=gQg^T$, by injectivity. A real linear subspace in a finite union of linear subspaces lies in one of them (proper linear subspaces have measure zero relative to it). Thus for this matching, picking that $g$ yields
$$
   d(P,Q)\le\sqrt2\,\operatorname{dist}((P,Q),\ker A)
                   \le C_A\|A(P,Q)\|_\infty .
$$
The second inequality is linear norm equivalence on the orthogonal complement of the kernel. Take the largest of finitely many constants and use the matching given by sorting, breaking ties arbitrarily.

Combining this bound with Sections 3–4 gives $d\le C E^{1/24}$, since the first scan needs only four centers, the second has 24 and $0\le E\le1$. This proves global uniqueness and a first error bound.

### A control that fails with a different cut

Replacing [136] by [210] can lose even uniqueness. Take $p=(-4,16,-12)$, $r=-p$ and common $q=(-15,-15,1)$; rescale both by $1/100$. Their diagonal multisets differ. The [111] lists agree, and for [210] the scaled list (before dividing by 5 and rescaling) is symmetric, with each of $\pm82,\pm62,\pm58,\pm22,\pm2$ repeated twice and two **additional** copies each of $\pm2$. Reversing the diagonal therefore leaves the [210] list unchanged, since the sign of the sole off-diagonal term is free. The audit checks these lists directly.

\newpage

# 9. Away from cubic response

At any nonzero trace-free tensor the multiplicity in the [136] list is at most eight. For each of its 24 linear forms in the five coordinates of a single tensor, append a constant coordinate one to its row. All rows together have rank six. Equal values on a set of rows imply that set has rank at most five: it is annihilated by the tensor coordinates and minus the common scaled value.

Extend any such row set to one of rank five using the other rows if necessary. By transitivity of the crystal action we can fix one member as the first row. This preserves affine dependence because the action is linear and invertible on the trace-free tensor space. Extend the first member to a basis of the rank-five flat. Thus only $\binom{23}4$ choices need examination. For every independent choice compute the normal by exact integer nullspace calculation and count all rows it annihilates. The result in **verify.py** is
$$
\begin{array}{c|rrr}
 \text{flat size}&5&6&8\\ \hline
 \text{independent choices}&6590&1670&595
\end{array}
$$
Dependent choices are discarded, since we require a basis. This proves the bound. A diagonal proportional to $(1,1,-2)$ attains eight.

By Section 4 the local exponent for moving center lists is therefore at least $1/8$ at every nonzero reference, and Section 8 transfers this to orbit distance. To justify uniformity for $\max(\|P\|_F,\|Q\|_F)\ge\eta>0$, suppose $d^8/E$ is unbounded there, considering pairs with positive error. Pass to convergent subsequences in the closed unit ball. Since $d\le2$, errors go to zero. The limiting tensors are equivalent by injectivity, so the two limiting lists coincide and have the stated cluster bounds. The local estimates contradict divergence.

This proves the desired ninth-power inequality off every neighborhood of the zero pair, with a neighborhood-dependent constant. It does not quantify its deterioration as the neighborhood shrinks.

\newpage

# 10. Constructing a ninth-order pair

Take
$$
 p=(1,t,-1-t),\qquad q=(\sqrt u,\sqrt v,0),\qquad u,v>0 .
$$
Let $A$ have coordinates $(p,q)$ and $B$ coordinates $(-p,q)$. We will scale the tensors together to satisfy the unit bound. Their first scans coincide. In the second scan the two surviving off-diagonal signs are independent, so negating the diagonal reflects the entire multiset through zero. All even center moments agree.

For odd $k$ let $m_k$ denote the [136] center moment of $A$. With $D_{abc}=a^2-c^2+t(b^2-c^2)$,
$$
 m_k=\frac{1}{6\cdot46^k}
  \sum_{(a,b,c)}\ \sum_{i=0}^{(k-1)/2}\ \sum_{j=0}^{i}
    \binom{k}{2i}\binom{2i}{2j}
   D_{abc}^{k-2i}
   (b^2c^2u)^j(a^2c^2v)^{i-j},
$$
the outer sum over all six permutations of $(1,3,6)$. This is polynomial, by averaging the two signs before taking square roots. The first moment vanishes identically by the trace condition.

The aim is to cancel $m_3,m_5,m_7$ while retaining $m_9$. Solving just the first of these gives
$$
              u=-\frac{25327}{7029}t(t+1)-tv .
$$
The other equations have multiple branches. Numerical root finding alone would not suffice: a residual in any lower moment would dominate as the scale went to zero. We next certify an exact root.

\newpage

# 11. A rational box

Use the center $c$ with exact decimal coordinates
$$
 \begin{pmatrix}
 -0.371915526486889559\\
  1.101752986949363895\\
  0.699250717861267828
 \end{pmatrix}
$$
in order $t,u,v$. Set $\delta=10^{-11}$ and use the cube $\|w\|_\infty\le\delta$ around zero. Let $f(w)$ be the column of the three moments $m_3,m_5,m_7$ at $c+w$, and $J=f'(0)$. For a polynomial $g=\sum_\nu g_\nu w^\nu$ define
$$
                  B(g)=\sum_\nu |g_\nu|\delta^{|\nu|}.
$$
This bounds the absolute value on the whole cube. The rational computation in **verify.py** checks $\det J\ne0$ and, for $T(w)=w-J^{-1}f(w)$,
$$
 \max_i B(T_i)<\delta/100,\qquad
 \max_i\sum_j B(\partial_j T_i)<1/100,\qquad
 B(m_9(c+w)+0.00122)<10^{-6}.
$$
Thus $T$ is a contraction of the closed cube into itself; its fixed point gives $f=0$ exactly. At this point both radicands are positive and
$$
                 -0.001221<m_9<-0.001219 .
$$
The diagonal has one positive and two negative entries, unlike its negative. Consequently $d(A,B)>0$.

### Independent numerical replay

Evaluating the actual signed projections instead of the moment polynomials, and solving in the variables $t,\sqrt u,\sqrt v$, gives $m_9\simeq-0.00122049070871335$. At detuning $1/8$, the absolute difference divided by the ninth power of the scale is about $0.00213902527$ at scale $10^{-6}$. These high-precision checks are diagnostic only. The rational box is the existence proof.

\newpage

# 12. Implication for resolution

For $0<h\le 1/\max(\|A\|_F,\|B\|_F)$ the pair $hA,hB$ is admissible. Each center moment of order $j$ scales by $h^j$. The [111] centers agree exactly, and the [136] moments agree up to order eight with a ninth-order difference of $2h^9 m_9$. All higher orders through 24 contribute $O(h^{10})$ to the moment discrepancy. Hence by Section 3–4,
$$
                E(hA,hB)\asymp h^9,\qquad d(hA,hB)=h\,d(A,B).
$$
In particular any exponent $\beta>1/9$ in a uniform bound $d\le C E^\beta$ fails. Physically, scaling the strain response down by a factor of ten can suppress the distinction between the profiles by roughly nine orders of magnitude in the weak-response limit.

There is also a direct check. For $\ell(z)=(1+z^2)^{-1}$ the difference of the second profiles on the whole window has expansion
$$
     L_{136}(hA;z)-L_{136}(hB;z)
     =-\frac{2m_9}{9!}\,h^9\ell^{(9)}(z)+O(h^{11}).
$$
All even terms cancel and the derivatives are uniformly bounded on the relevant compact real interval. The ninth derivative is not identically zero. This gives the same two-sided order without reconstructing moments.

The power law is a deterministic limitation on inferring the tensor from the profiles in a fixed error norm. Interpreting it as a sample complexity or a time to measure would require a noise model and a protocol.

\newpage

# 13. Testing the opposite-diagonal family

There is no fixed pair of the form $(p,q)$ and $(-p,q)$ that is inequivalent but agrees in all center moments through nine. Here $q$ need not have a vanishing entry. We prove this restricted statement to clarify where the hard pair search stops.

Take the [136] moments **without** the divisor $46^k$, and let $D_k$ be half the difference on reversing $p$. Write
$$
  R=\sum p_i^3,\qquad V=\sum p_iq_i^2,\qquad W=q_1q_2q_3 .
$$
Expansion of the 24 terms gives
$$
 D_3=\tfrac{25327}3 R-7029 V,\qquad
 D_6=W(328237920 R-91095840 V).
$$
The audit verifies these identities symbolically in five independent tensor entries. If $W\ne0$, the two linear equations have nonzero determinant after division by $W$, so $R=V=0$. Since $R=3p_1p_2p_3$ on the trace-zero plane, either $p=0$ or the two nonzero diagonal entries are opposite. In the latter case their associated $q_i$ have equal absolute value by $V=0$. Section 5 gives equivalence in both cases.

For $W=0$ permute to $q_3=0$. Unless $p=0$ we may arrange $p_1\ne0$, then divide everything by $p_1$, and use the parameters of Section 10 with $u,v\ge0$ since signs do not matter. Substitute the formula for $u$ from $m_3=0$ into $m_5,m_7,m_9$ and clear constant denominators. Call the resulting polynomials $G,H,J$ in $t,v$.

\newpage

# 14. Elimination and the remaining test

The two resultants $\operatorname{Res}_v(G,H)$ and $\operatorname{Res}_v(G,J)$ have degrees 18 and 24 in $t$. Their monic greatest common divisor, computed over the rationals in **audit.py**, is
$$
                          t^5(t+1)^5 .
$$
The code independently generates the even powers of the signed fluctuation by the recurrence with roots $(bc\sqrt u\pm ac\sqrt v)^2$. Every common zero must annul both resultants; we need no converse. For $t=0$ we have $u=0$ and can exchange slots one and three. For $t=-1$ we have $u=v$ and exchange slots one and two. Both pairs are equivalent, proving Section 13.

### What a general disproof would require

Write $s=\max(\|P\|_F,\|Q\|_F)>0$, $X=P/s$, $Y=Q/s$ and $b=d(X,Y)$. By Section 9 we only need to examine $s\downarrow0$. The question is equivalent to a positive lower bound for
$$
 \frac{\displaystyle\max_{a,j}s^{j-9}|M_{a,j}(X)-M_{a,j}(Y)|}{b^9}
$$
over $0<s\le1$, $\max(\|X\|_F,\|Y\|_F)=1$, $b>0$. Use orders 1 through 4 and 1 through 24, respectively. If $b$ stays bounded below along a violating sequence, a compactness limit must be an inequivalent fixed pair agreeing through order nine. Conversely such a fixed pair would refute the bound by scaling.

If $b\to0$, fixed-pair separation would not by itself give the required uniform inequality. One necessary condition is $s^{15}/b\to0$: Section 9 applied to $X,Y$ gives a moment discrepancy at least $c b^8$, and all weights in the numerator are at least $s^{15}$. This leaves a regime of jointly shrinking and coalescing pairs.

\newpage

# 15. A polynomial formulation

A general proof can work solely with the center moment polynomials. Let $D_g=\|P-gQg^T\|_F^2$. For each of 24 choices of $g$, consider both tensors in the trace-free closed unit ball, restricting to $D_g\le D_{g'}$ for every $g'$. On this set the target is equivalent, up to a fixed change of constant, to
$$
              D_g^9\ \le\ C'\sum_{a,j}(M_{a,j}(P)-M_{a,j}(Q))^2 .
$$
The sum has 28 terms and may include identically zero first moments. This follows by squaring the proposed inequality and comparing finite-dimensional norms. Every coefficient in this formulation, except the constant to be established, is rational. It suffices to certify any common positive integer $C'$.

A counterexample need not be an exact collision. For example, an algebraic arc in one such region on which the right-hand sum vanishes to higher order than $D_g^9$ would suffice. A large but finite condition number, a small floating residual, or a single violating pair for one specified constant would not. The exact elimination above deals only with the restricted form in Section 13.

### Distinct notions of resolution

Equal integrated weights do not require physically assigning each line. The model uses the sum even when many centers coincide. Knowledge of a labelled list instead would replace a mixture problem by a linear one. Knowledge of just the number of visible peaks would lose much of the information used here.

The shape, width, frequency reference, line strength normalization and strain directions are fixed. Unknown relative populations, extra species, instrument response, calibration uncertainties, unremoved hydrostatic shifts and nonlinear changes of the transition are separate problems.

\newpage

# 16. Sources

1. A. A. Radkevich, S. D. Krasin, O. V. Khronusova and N. O. Zhadnov, [Thorium-229 nuclear transition in calcium fluoride: inhomogeneous broadening, linear quadrupole Stark effect and site symmetry identification](https://arxiv.org/pdf/2612.18905v2), 17 December 2026, Eqs. (32)–(35) and Table III. Motivation for a linear strain response of differently oriented sites; also discusses limitations of resolving separate sublines.
2. K. G. McGuigan, E. McGlynn, F. O'Cairbre, J. Love and M. O. Henry, [Piezo-spectroscopic induced perturbations for defects in cubic crystals under uniaxial stress applied along arbitrary low-symmetry crystal directions](https://doi.org/10.1088/0953-8984/12/31/307), *J. Phys.: Condens. Matter* **12** (2000), 7055. The axis and silicon example are described in the publisher abstract.
3. R. Balan and E. Tsoukanis, [G-Invariant Representations using Coorbits: Bi-Lipschitz Properties](https://arxiv.org/pdf/2308.11784v4), Theorem 1.4, August 2025. See also [Stability of sorting based embeddings](https://arxiv.org/pdf/2410.05446v1), with M. Wellershoff. These results concern sorted lists before profile broadening.
4. A. S. Bandeira, B. Blum-Smith, J. Kileel, J. Niles-Weed, A. Perry and A. S. Wein, [Estimation under group actions: recovering orbits from invariants](https://arxiv.org/pdf/1712.10163v4), June 2023. Background on projections, separating invariants and moment order; distinct sampling model.
5. P. Liu and H. Ammari, [Super-resolution of positive near-colliding point sources](https://arxiv.org/pdf/2212.00536v1), December 2022. Cluster sensitivity in a different, band-limited model.
6. H. Wang and R. Zhao, [Identification of the thorium defect sites in thorium-229 calcium fluoride nuclear clocks](https://arxiv.org/pdf/2612.12630v1), December 2026. Microscopic site assignments using electronic structure and other data. Our inverse target is only a response tensor modulo cubic equivalence.

The sharp power in Section 1 is newly proposed. Sections 3–15 and the computations are supporting results for review.
