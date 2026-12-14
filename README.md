# Two rows of a null incidence determinant determine generic vacuum metric jets

Public preprint by Ronak Patel (Avon Labs). Start with [Manuscript.pdf](Manuscript.pdf) or [the LaTeX source](Manuscript.tex). See [limitations](LIMITATIONS.md) before interpreting the computation.

## Results

- Theorem 1 gives a constructive bijection between free off-diagonal tangent-sky graph sections and framed complex vacuum normal jets. The proof covers every formal degree and gives analytic realization separately for each finite jet.
- Theorem 3 recovers a generic degree-N jet from the two rows of a scalar incidence determinant through total degree N+5, modulo one reciprocal constant. The one-degree lower bound fails by an explicit kernel. One calibration fixes the constant.
- Theorem 4 isolates the mixed fourth-order metric tensor. Removing it alone creates a degree-two Ricci defect equal to two thirds the Hessian of the harmonic lift of the product of the two input quartics.
- Section 6 gives a rational degree-six example with no local Killing algebra in any analytic realization. Its two Petrov discriminants are 729 and 5832. The determinant of four scalar invariant gradients is -472392/25.

## Reproduction

Use Python 3.11 or newer with SymPy 1.14.0 for the second program. The first program needs only the standard library. Run from this directory.

~~~sh
sha256sum -c SHA256SUMS.txt
python3 verify_primary.py
python3 verify_independent.py
~~~

An existing Python environment with SymPy may be used in the second command that runs a verifier. No network or accelerator is needed for either. To re-typeset the paper, use Tectonic with the standard LaTeX bundle or two passes of a current LaTeX installation. The supplied PDF used Tectonic. Binary PDF metadata can differ across builds.

| Program | Method | Positive checks | Rejected controls | Exit |
|---|---|---:|---:|---:|
| [Primary](verify_primary.py) | Normal coordinate Christoffel curvature, Python fractions, sparse elimination, inverse optical series | 321 | 15 | 0 |
| [Independent](verify_independent.py) | Radially parallel diagonal Cartan frame, SymPy rational polynomial rings, separate row reduction, Jacobi equation | 374 | 16 | 0 |

The counters count successful program predicates of different sizes. They are not counts of independent theorems. The exact controls are named in [primary.log](primary.log) and [independent.log](independent.log). Each program raises on a failed positive test or an undetected control. Controls include altered torsion, Bianchi identities, chiral signs, scaling, row data and quartic backreaction. Some controls attack a local identity directly. The deletions of the physical quartic term go back through a four-dimensional Ricci computation.

## Coefficients and independent checks

[jet.json](jet.json) contains the 492 nonzero upper-triangular metric coefficients. Each row is an array of two zero-based metric indices, four nonnegative monomial exponents in the marked coordinate order and a rational string. There are no factorials. Fill the symmetric lower triangle and set omitted coefficients to zero through degree six. Both programs build their own metric from the prescribed two screen entries before reading this file for comparison. Neither reads the other program or its output log. The primary program's optional --write flag regenerates the fixture and is unnecessary for verification.

The coordinate calculation uses base-16 monomial keys for these finite degrees. The independent calculation uses ordinary polynomial rings. Both compute the complete connection and its spin decomposition, curvature, Ricci, Weyl quartics, scalar gradients and algebraic and differential Bianchi identities. Contracted Bianchi at the retained orders follows directly by differentiation of identically zero Ricci. The coordinate program also checks the mixed tensor and defect on a basis of 25 quartic products. The Cartan calculation recovers trace-free tidal coefficients from scalar rows and checks all two-variable determinant coefficients through degree ten for a pair separated at degree eleven.

## Review priorities

1. Check the marking and transitions in the sky construction and the kernel proof in Lemma 2. The graph is measured in an affine Jacobi splitting.
2. Test the regularity condition on the reflected root, the highest-degree ambiguity and the sharp lower bound in Theorem 3.
3. Check the polarization constants, the independent tensor deletion tests and the analytic finite realization argument. Distinguish formal existence from convergence.
4. Assess originality against the prior work cited in the paper. No priority claim beyond the stated scope is implied.

## License

Verification scripts and data (`verify_primary.py`, `verify_independent.py`, `jet.json`, logs) are released under the MIT License; the manuscript (`Manuscript.tex`, `Manuscript.pdf`) is released under CC BY 4.0. See [LICENSE](LICENSE).
