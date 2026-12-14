# Conditional Chowla–Milnor and polynomial relations of Hurwitz values

Research note, 14 December 2026. The full transcendence-dependent scope
is conditional on Input D, a preprint claim with a supplied argument
not independently verified here. The small-modulus subcase of §3 instead
deduces its result from the independently replayed Lean HoffmanBasis
theorem, with no conjectural premise. The cyclotomic and finite
linear-algebra calculations do not assume Input D.

## 1. Problem and exact scope of the input

For integers k≥2 and q>1, the Chowla–Milnor conjecture asks whether the
φ(q) numbers ζ(k,a/q) with 1≤a<q and gcd(a,q)=1 are linearly independent
over Q. The strong version includes 1. See [Gun, Murty and Rath,
Canad. J. Math. 63 (2011), 1328–1344](https://doi.org/10.4153/CJM-2011-034-2),
especially their Theorem 4 giving a conditional argument from the
polylogarithm conjecture, not the input used here. [Li Lai and Jia Li,
arXiv:2505.12687v3 (22 October 2026)](https://arxiv.org/abs/2505.12687)
gives a lower bound of logarithmic size on the dimension of the part of
opposite parity.

**Input D (unverified upstream preprint result).** Write T=2πi.
The numbers T and
    Y_{k,ψ}=L(k,ψ),    k≥2, ψ primitive, ψ(−1)≠(−1)^k
are jointly algebraically independent over the field Falg of algebraic
numbers, with different pairs (k,ψ) indexing different coordinates.
The primitive character of conductor 1 is included, so Y_{k,1} is
ζ(k) at odd k. This is precisely the part needed here of [Goel,
*Catalan's Constant and Its Cousins Are Transcendental*, v1.03,
Theorem 1.1](https://github.com/david44hello/paper_catalans-constant-and-its-cousins-are-transcendental).
The author also includes prime logarithms, which we do not need.
Goel derives the input using his [mixed Tate period preprint, v1.04,
Corollary 1.3](https://hexagonmath.org/2612.01575v1), itself using
[OpenAI, *Monodromy and algebraic relations among periods*, Theorem 7.3](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Monodromy-and-algebraic-relations-among-periods-December-11-2026/paper.pdf)
and motivic/étale comparison inputs. The [official Lean scope
note, family 382](https://github.com/openai/math/blob/main/lean/docs/382.md)
explicitly excludes the general period monodromy bound and comparison
statements from the Comparator-covered results. Goel's current
repository does not provide a Lean proof of Input D. We use this
theorem as a hypothesis, not as a result we verified or as a declaration
that the Chowla–Milnor conjecture is unconditionally settled.

## 2. Two exact transforms

Use aq to denote the residue a in G_q=(Z/qZ)^×. Write U_{k,q}(a)=ζ(k,a/q)
for its usual representative in (0,1). For q=1 use G_1={1},
U_{k,1}(1)=ζ(k). Put ε=(−1)^k. The usual character Fourier inversion gives
    U_{k,q}(a) = q^k/φ(q) Σ_{χ mod q} conjugate(χ(a)) L(k,χ).
A character χ modulo q is induced by a unique primitive ψ of conductor
f|q. Consequently
    L(k,χ) = E_{q,ψ}(k) L(k,ψ),
    E_{q,ψ}(k) = Π_{p|q, p∤f} (1−ψ(p)p^(−k)).
All the finite Euler factors here are nonzero, and have algebraic
coefficients. This formula applies at conductor 1 with ψ=1 over primes.

For 0<x<1 the bilateral lattice sum satisfies
    B_k(x) := ζ(k,x)+ε ζ(k,1−x)
             = (−1)^(k−1)/(k−1)! · (d/dx)^(k−1)[π cot(πx)].
The identity follows by differentiating the partial fraction for π cot
at least once, after which the bilateral sum converges absolutely.
If w=exp(2πix), then
    B_k(x)/T^k = R_k(w),
    R_k(w)=(−1)^(k−1)/(2(k−1)!) (w d/dw)^(k−1) [(w+1)/(w−1)].
This is rational over Q, with no pole away from w=1. It also satisfies
R_k(w^(−1))=ε R_k(w). In particular at q≥2 the normalized bilateral
value belongs to F_q=Q(ζ_q), ζ_q=exp(2πi/q). Every cyclotomic Galois
element u sends it exactly to R_k(ζ_q^(ua)). There is no extra sign
from i because the normalization uses T, not π.

Take the character Fourier transform of this bilateral identity. If
χ(−1)=ε (call this critical), then the exact coefficient is
    L(k,χ) = c_{k,q,χ} T^k,
    c_{k,q,χ} = [1/(2q^k)] Σ_{a∈G_q} χ(a) R_k(ζ_q^a) ∈ Falg.
If χ(−1)≠ε the same sum is zero instead. Every critical c_{k,q,χ} is
nonzero by the absolutely convergent, nonvanishing Euler product
at integer k≥2. At q=1 critical occurs only at even k, when the Euler
evaluation of ζ(k) supplies the usual nonzero rational coefficient
of T^k.

**Critical span lemma (unconditional).** At q≥2, the rational span of
the R_k(ζ_q^a), a∈G_q, is the eigenspace F_q^ε of complex conjugation
on F_q. Indeed it is contained in that eigenspace. The matrix of Galois
conjugates of these elements, indexed by u,a∈G_q, has character Fourier
eigenvalues up to inverting column labels given by the character sums
above: nonzero for exactly the characters with χ(−1)=ε. Thus its rank
is precisely the dimension of the corresponding conjugation eigenspace.
Ranks of embedding matrices equal rational linear rank of the elements
because the map F_q⊗_Q Falg → ∏_{u∈G_q} Falg of all embeddings is an
isomorphism. This extends to q=1 with the convention that the critical
span is Q for even k, zero for odd k. This is a character-matrix proof
of the relevant cyclotomic Okada statement; the result itself is prior
work.

## 3. Conditional Chowla–Milnor, including the strong version

In a relation c+Σ_a r_a U_{k,q}(a)=0 with rational coefficients, use
the two transforms to write the sum as a linear combination over Falg
of 1,T^k, and the noncritical primitive Y_{k,ψ}. Distinct characters of
the **same modulus q** have distinct primitive ancestors. Input D
forces all noncritical coefficients, and also c, to vanish. By
character inversion this means r_{−a}=ε r_a. The remaining relation
after division by T^k is a rational linear relation among the
normalized bilateral values, with indices a taken one per pair ±a.
The critical span lemma proves those values are rationally independent
(since there are φ(q)/2 at q≥3). Thus every r_a vanishes. The case q=2
is also covered: its single value is (2^k−1)ζ(k), and this value is
transcendental by the classical even-k formula or the odd-k
independence input. Thus adjoining 1 causes no relation in this case. This proves the strong conjecture conditional
on D. The linear argument needs only independence of
1,T^k,Y_{k,ψ} over Falg at each individual modulus and weight, not the
joint polynomial-strength hypothesis.

### Direct family-382-covered subcase of the dependency

For odd k and q in {2,3,4,6}, the only noncritical character mod q
is the principal character (q=2 has only that character). The proof
then uses solely independence of π and ζ(k) over Falg, not Goel.
The family-382 challenge declaration is
`OAI.NumberTheory.Transcendence.MixedTate.Hoffman.algebraicIndependent_pi_oddZeta`
in [HoffmanBasis.lean](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/ComparatorChallenges/HoffmanBasis.lean),
with solution module
`OAI.NumberTheory.Transcendence.MixedTate.HoffmanBasis`. [Andrew
Sutherland's separate replay](https://math.mit.edu/~drew/leopoldt/#hoffmanbasis)
records the exact statement and passing Comparator and kernel checks
for commit `0a7d702ba75d`; the challenge's `sorry` slots are the
statements to match, not the solution. Thus this subcase reduces to
an explicitly Comparator-checked theorem, unlike D. It is a deduction
from a proved input, not a conditional theorem assuming an open
conjecture. The elementary reduction in this note has not itself
been formalized or kernel-checked.
At even k,q=2 the result follows unconditionally from ζ(2j) being a
nonzero rational multiple of π^(2j). At even k and q=3,4,6 the same
shortcut generally does not apply.

## 4. Full polynomial kernel for arbitrary selected entries

Here the coefficient field is Falg. If a smaller subfield K⊂Falg is
desired, the complete K-polynomial ideal is **the contraction** of
the described ideal to K[inputs], not the same linear equations with
non-K coefficients casually retained.

Choose any finite list of triples (k,q,a), even incomplete groups of
residues at one denominator, and let x_(k,q,a) stand for the
corresponding Hurwitz value. Reduce any fraction before forming the
list. Form the homomorphism of polynomial rings
    Φ: Falg[x_(k,q,a)] → Falg[t,y_{k,ψ}]
by replacing U_{k,q}(a) in Section 2 with the exact character formula,
putting critical L(k,χ)=c_{k,q,χ}t^k, and noncritical
L(k,χ)=E_{q,ψ}(k)y_{k,ψ}. Only finitely many y occur.
Then the exact polynomial relation ideal under Input D is ker Φ:
evaluation at the true T,Y is injective on the target. This is an
explicit finite algorithm by elimination: intersect the ideal
generated by x_i−Φ(x_i) in the bigger polynomial ring with Falg[x_i].
All computed coefficients are cyclotomic. If desired, elimination
may be performed over the single cyclotomic field containing them
and then extended to Falg by base change.

A finer structural version avoids large elimination. For each weight
k write the formal vector of observations as
    X_k = A_k y_k + v_k t^k,
where columns of A_k are indexed by the distinct noncritical primitive
characters used at that weight, and v_k is the critical column. Put
r_k=rank(A_k), δ_k=rank([A_k | v_k])−r_k∈{0,1}.
Invertible linear changes of the observation coordinates yield r_k
variables of the form independent linear y coordinates plus algebraic
multiples of t^k; the remaining coordinates are zero except that
if δ_k=1 one of them is exactly Z_k=t^k after rescaling. This follows
by reducing A_k to echelon form and inspecting its zero rows in
[v_k]. Independent linear coordinates of y can be extended to a
basis, and translation by a multiple of t^k is a triangular
polynomial automorphism with t fixed. Thus all r=Σ_k r_k translated
coordinates are algebraically independent together with t.

It follows that:
1. The exact transcendence degree is Σ_k r_k + 1_{some δ_k=1}.
2. In the new coordinates the ideal is generated by the coordinates
   found to be zero and the toric binomials
       Π_{k:δ_k=1} Z_k^{u_k} − Π_{k:δ_k=1} Z_k^{v_k}
       with Σ_k k u_k = Σ_k k v_k.
   This is immediate from linear independence of different monomials
   in a ring of polynomials in t and the independent translated
   coordinates. For a finite generating set, eliminate t from
   the equations Z_k−t^k. Pairwise binomials need not be presented
   as the whole ideal for general sets of weights.
3. Equivalently the observation ring is a polynomial ring in r
   variables over the numerical semigroup algebra generated by
   t^k for weights with δ_k=1. If no such weights exist, the base
   ring is Falg alone.

For full sets of residues per selected (k,q), r_k is exactly the
number of distinct opposite-parity primitive characters whose
conductors divide at least one selected modulus at weight k. This
follows by inverting the full character transform at every modulus
and dividing out nonzero Euler factors. In this full-residue case,
δ_k=1 exactly when at least one selected modulus supports a critical
character (always at q≥3). For example full residues at q=5, weights
2 and 3, give two noncritical variables at each weight and two
critical coordinates Z_2,Z_3. The transcendence degree is 5, with one
nonlinear relation Z_2^3=Z_3^2 after the stated linear simplifications.
There is no contradiction with rational linear independence at
either weight separately.

## 5. Exact linear dimension over an arbitrary number field

Fix weight k and a nonempty family of moduli Qset. Let N=lcm(Qset),
G=G_N, F=F_N, E=K∩F for a number field K⊂C, and H=Gal(F/E)≤G.
For η∈{+1,−1} put
    S_η = { χ mod N : χ(−1)=η, cond(χ) divides some q∈Qset }.
Then, conditional on Input D,
    dim_K Span_K { U_{k,q}(a) : q∈Qset, a∈G_q }
       = |S_{−ε}| + |{χ|_H : χ∈S_ε}|.
The critical summand and its dimension do not need Input D.

For the critical term, the critical span lemma gives, after division
by T^k, the rational subspace W=Σ_{q∈Qset} F_q^ε⊂F. In the product
of all embeddings F⊗_Q Falg ≅ Falg^G, its scalar extension is the span
of the characters in S_ε. Indeed F_q corresponds to functions constant
on cosets of the kernel of G→G_q, and taking the ε-eigenspace of −1
keeps the required parity. The embeddings of FK over K restrict
to exactly H on F. Scalar extension of the map W⊗_Q K→FK to Falg
is thus the projection to these coordinates. Its image is spanned
by the characters χ|_H, and different characters of H are independent.
This gives the claimed critical rank even when K meets the cyclotomic
field nontrivially.

For the opposite-parity term, one can avoid questions about the
field of Fourier coefficients by working on rational-valued functions
on G_q. Let ℒ_q(f)=Σ_{n≥1,(n,q)=1} f(n)/n^k. For p not dividing q let
τ_p f(a)=f(pa). Inclusion–exclusion gives
    ℒ_N(inflate_{q→N} f) =
       ℒ_q( Π_{p|N,p∤q} (I−p^(−k) τ_p) f ).
Each factor is invertible over Q: if τ_p has order d, its inverse is
(Σ_{j=0}^{d−1} p^(−kj) τ_p^j)/(1−p^(−kd)).
These operators preserve parity. Hence the subspaces of opposite
parity at each q are identified with inflated rational function
spaces on G_N, and their sum has dimension |S_{−ε}| by Fourier
decomposition. On that sum ℒ_N is injective after extension to K:
its character coefficients are transformed into distinct primitive
L values times nonzero algebraic Euler factors, and Input D makes
these independent over Falg. It also makes this summand disjoint
from the critical T^k part. This concludes the dimension statement
and provides a rational algorithm for all linear relations when
K=Q, without choosing algebraic Fourier bases.

For a single q≥3 the formula simplifies to
    φ(q)/2 + [K F_q^+ : K],
where F_q^+ is the maximal real subfield. Indeed each conjugation
eigenspace is an F_q^+-line (the − line generated by any nonzero
anti-real element); its K-span has the degree shown. Equivalently
the second term is (φ(q)/2)/[K∩F_q^+:Q]. So the condition for
full rank at a single q over K is K∩F_q^+=Q, not disjointness
from the whole cyclotomic field. Example at q=5:
rank 4 over Q or Q(i), and rank 3 over Q(sqrt(5)).

For K=Q the rank formula yields the number of primitive characters
of conductors dividing at least one selected modulus, independent
of k. The common-modulus injectivity gives as well
    ⋂_{q∈Qset} V_k(q) = V_k(gcd(Qset))
for the rational Chowla–Milnor spaces, using V_k(1)=Q·ζ(k).
Indeed their corresponding inflated function spaces have
intersections given by the common character set. Distinct weights
add no rational linear relations other than those within each
weight: the separate Y's and the distinct monomials t^k are
linearly independent over Falg. The polynomial relation between
critical powers in Section 4 is a different matter.

## 6. Prior art and verification boundary

- Gun–Murty–Rath Theorem 4 already proves the unstrengthened
  Chowla–Milnor implication from the different Polylog conjecture.
  The rational/critical-parity arguments have substantial precedent.
- [Bharadwaj–Pathak, JNT 238 (2022), 978–1011](https://doi.org/10.1016/j.jnt.2021.10.011)
  treat periodic Dirichlet-series relations and modulus induction,
  conditional on the Polylog conjecture in the relevant cases.
  Our common-modulus transform is a direct Euler-factor version
  for unit-supported functions. Their cited Polylog hypothesis
  does not give the algebraic-independence input used here.
- [Bharadwaj, JRMS 34.4 (2019), 411–416](https://www.mathjournals.org/jrms/2019-034-004/2019-034-004-005.html)
  studies dimensions of the **canonical subspaces** over arbitrary
  number fields; [Gun–Kandhil–Philippon, arXiv:2212.00366](https://arxiv.org/abs/2212.00366)
  treat critical Dirichlet values across coprime moduli and products.
  The unconditional critical subspace is not claimed as original
  in those previously treated cases.
- [Chatterjee, arXiv:1308.6448](https://arxiv.org/abs/1308.6448)
  studies the strong version. A [MathDB topic entry](https://mathdb.com/database?tag=transcendence)
  still indexed the ordinary problem as open before the new upstream
  preprints. No public direct use of Goel v1.03 to obtain these full
  selected-entry polynomial ideals and simultaneous arbitrary-field,
  arbitrary-modulus dimensions was located in the searches on
  14 December 2026. This is not an exhaustive priority claim.
  The exact upshot is the above implication and classification
  **conditional on D**, not an unconditional resolution.

Finite verification code independently checks the group characters,
conductor tests, cyclotomic critical matrix ranks and examples.
It cannot check the transcendence input.
