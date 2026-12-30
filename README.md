# Which quantum cosmological billiards have exactly one evolution?

**Arhan Canli** (Quantavane). Preprint, version 1.0, 30 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
In a homogeneous universe with diagonal metric the quantum constraint is a wave operator on a flat space of logarithmic scale factors,

    Θ = p₀² − |p|² − U,   U = Σ cⱼ e^{wⱼ},   p = −i∂,

and with a free field φ as clock the equation is −∂²Ψ/∂φ² = ΘΨ. Each exponential acts like a wall of a billiard table. The formula alone fixes the evolution if Θ, defined on smooth functions of compact support, has **exactly one self-adjoint extension**. Otherwise something must be added, for example a boundary condition at infinite volume.

An [earlier paper](https://github.com/arhancanli/quantavane-unique-quantum-cosmology) treated walls with positive coefficients. Round spheres give negative coefficients. This paper allows both signs.

## The results
Write ⟨w,w′⟩ = w₀w₀′ − w·w′, |w| = ⟨w,w⟩^{1/2} for timelike w, and w(T) for the value of w at a vector T.

1. **One extension.** Let there be at least one negative wall, and let all negative walls l be timelike and directed to the future. If some timelike unit vector T satisfies |l| + l(T) > 2 max w(T) for all negative walls l, and w(T) ≥ 0 for all positive walls w, there is exactly one extension.
2. **Infinite indices.** Let there be at least two variables. If one wall c e^w with c⟨w,w⟩ > 0 dominates in its own direction (⟨w′,w⟩/⟨w,w⟩ < 1 for all other walls w′), both deficiency indices are infinite.
3. For one positive wall w and one negative wall l, both timelike, in at least two variables, the two results meet: exactly one extension if ⟨l,w⟩ > ⟨w,w⟩, infinite indices if ⟨l,w⟩ < ⟨w,w⟩.
4. **Products** of round spheres, hyperbolic spaces and a flat torus in spacetime dimensions 4 to 11, with the radii as variables:

| | at least one sphere | hyperbolic factors, no sphere | flat torus only |
|---|---|---|---|
| Λ < 0 | one | one | one |
| Λ = 0 | **one** | infinite | one |
| Λ > 0 | infinite | infinite | infinite |

One exception: for Hʰ × Tᵏ with one radius for each factor, Λ = 0 and a modulus of the torus as clock, only one variable is left, and the indices are (1,1).

5. **Eleven-dimensional supergravity**, homogeneous models with constant fluxes, a modulus of the torus as clock: exactly one extension for S⁴ × T⁶ and S⁷ × T³ with flux, infinite indices for a flat torus T¹⁰ with four suitable electric fluxes.
6. **An unstable orbit.** For U = e^{4t}(c − b cosh 2y), c > b > 0, a classical orbit reaches infinity in finite time, and Θ still has exactly one extension. The orbit is unstable, and a wave packet that follows it spreads away from it.

## What was known
- Cosmological billiards: **Vladimir Belinskii**, **Isaak Khalatnikov**, **Evgeny Lifshitz**, **Charles Misner**, **Thibault Damour**, **Marc Henneaux**, **Hermann Nicolai**. Quantum billiards of supergravity: **Axel Kleinschmidt**, **Michael Koehn**, **Hermann Nicolai**.
- Quantum cosmology on products of Einstein spaces with form fields: **Vladimir Ivashchuk** and **Vitaly Melnikov**.
- For the flat isotropic universe with Λ > 0 there is more than one extension: **Tomasz Pawłowski** and **Abhay Ashtekar** ([arXiv:1112.0360](https://arxiv.org/abs/1112.0360)).
- That classical and quantum completeness are different properties: **Jeffrey Rauch** and **Michael Reed** (1973). On closed manifolds: **Yves Colin de Verdière** and **Corentin Le Bihan**, **Kouichi Taira**. Result 6 adds one more mechanism, not the fact.

The paper has more references and says what was searched. The search was limited. We make no claim of priority.

## What is not shown
- The models are homogeneous. Nothing is proved about the full theory of supergravity or of quantum gravity.
- The full system of walls of eleven-dimensional supergravity (E₁₀) spans all directions. It has no clock of the kind used here, and the question stays open for it.
- The spheres in result 4 are round. Squashed spheres in products are not covered.
- Result 1 is sufficient, not necessary. Result 6 is proved for one family of potentials.
- One extension does not mean that a singularity is absent.

## Program
The proofs are by hand. `programs/checks.py` (Python 3.9 or newer with numpy, a few seconds) checks the table of walls, the products and the exact transformation behind result 6 with fractions, and tests the inequalities of the proofs at random points; the latter is a test, not a proof. It contains controls, false statements that it has to reject. The operator parts of the proofs are not checked by a program.

    cd programs
    ./run_and_check.sh python3 checks.py

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. They use a proposition of the preprint [The quantum mixmaster universe has exactly one evolution](https://github.com/arhancanli/quantavane-quantum-mixmaster). AI tools were used for assistance in all parts of this work: finding and writing the proofs, the program, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
