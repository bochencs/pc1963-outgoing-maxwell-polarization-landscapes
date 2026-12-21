# Continuous validation from finite matrices for PC-1963

The argument below gives a convergent error test for the continuous landscape and outgoing spectrum in a periodic slab of disjoint cuboidal grains. It uses the notation in §§1–4 of PC1963.tex. The posterior test has not been evaluated for the eighteen-grain example. In particular the 244-dimensional example alone does not validate a continuous pole.

## 1. Why finite projections can converge

Let \(P_j\) be orthogonal projections converging strongly to the identity on X, for instance Fourier cutoffs and piecewise constant panels with both resolutions increasing. Use \(\chi_j=P_j\chi P_j\), \(P_j^{\rm long}=P_j P P_j\), \(K_j=P_j K P_j\), \(A_j=I+P_j^{\rm long}\chi_j\) and \(H_j=I+\chi_j\). Then \(A_j^{-1}\) is bounded by \(1+M\), since both compressed nonnegative operators satisfy the original norm bounds. It converges strongly to \(A^{-1}\) by the inverse identity. The positive square root of \(H_j\) and its inverse converge strongly by uniform polynomial approximation. Although neither \(P\) nor the contrast needs a norm-convergent compression, one has
\[
    T_j^{\rm proj}=H_j^{1/2}A_j^{-1}K_j\chi_j H_j^{-1/2}
         \longrightarrow T\qquad\text{locally uniformly in }\mathfrak S_2 .
\]
Indeed strong convergence on the left and strong convergence of adjoints on the right suffice on finite-rank operators, which approximate the compact family of kernels on each closed frequency disk in the Hilbert–Schmidt norm. The product structure here is the one used by check_slab.py. For a common set of landscape parameters and common upper bound b, Cauchy estimates then give trace-norm convergence of the landscapes by §3 below. To recover the literal physical densities use the embedding
\(U_j=H^{1/2}P_jH_j^{-1/2}P_j\), an isometry on \(P_j X\) converging strongly to I. Hence \(U_j F_j U_j^*\to F\) in trace norm. The same proofs apply in one common reducing symmetry sector.

On a compact frequency set where \(I-T\) is invertible, eventually all the approximations are invertible. On any isolated-pole contour they eventually have the correct total multiplicity by the homotopy argument of §4. This does not give a rate at a fixed spatial cutoff.

## 2. A computable Hilbert–Schmidt error

Fix a complex frequency circle of radius R about a regular real center in a threshold-free analytic disk. Put \(W=|k_0|+R\), and let Ht denote the slab height, distinct from the weight H. For a basis map \(\Phi:\mathbb C^m\to X\) of orthonormal horizontal Bloch modes and vertical panel indicators in all components put \(C(k)=\Phi^*K(k)\Phi\). We need two errors
\[
  \sup_{|k-k_0|=R}\|K(k)-\Phi C(k)\Phi^*\|_{\mathfrak S_2}\le\delta_K,
   \qquad \|\Phi-A U\|_{\mathfrak S_2}\le\delta_A
\]
where U has m columns approximating \(A^{-1}\Phi\). U may use a much finer basis than \(\Phi\).

Take the horizontal cutoff \(|p|_\infty\le N\) for reciprocal integer index p. Write \(q_p\) for the shifted horizontal vector. Beyond N one can enforce \(|q_p|\ge c|p|_\infty\) and \(|q_p|\ge\sqrt2\,W\) by increasing N. For each omitted mode, Plancherel on the whole vertical line followed by compression gives
\[
 \|K_{q_p}\|_{\mathfrak S_2}^2\le
 \frac{\mathrm{Ht}}{2\pi}\int_{\mathbb R}
      \frac{8W^4}{(|q_p|^2+\zeta^2)^2}\,d\zeta
      =\frac{2\,\mathrm{Ht}\, W^4}{|q_p|^3}.
\]
The sum is at most \(16\,\mathrm{Ht}\,W^4/(c^3 N)\) since the shell of integer radius j has \(8j\) points. For each retained mode the kernel of \(K_q\) is a continuous function of vertical difference on the closed height interval. The delta terms cancel, as do the derivative jumps in the mixed blocks of \(D(k)-D(0)\). Bound the Frobenius norm of its derivative separately on each side of zero by \(L_q\), uniformly on the circle. The displayed kernels in §2 of the manuscript give finite bounds by elementary exponentials, using the separate zero-order formula for \(q=0\). Projection in both vertical variables averages the kernel on each panel pair. If the largest panel length is h, the squared error there summed over retained modes is bounded by \(4h^2\mathrm{Ht}^2\sum_q L_q^2\). Adding the two squared bounds supplies \(\delta_K^2\). Choose N first and then h. The retained matrix entries are elementary integrations of exponentials.

For the static error let \(u_i,\phi_i\) denote corresponding columns of U and \(\Phi\). Take \(u_i\) in a finite basis of the same type, and write \(a_i=\chi u_i\). If \(Q_J\) retains horizontal orders through J, then
\[
 \|\phi_i-Au_i\|
 \le \|\phi_i-u_i-P Q_J a_i\|
       +\left(\|a_i\|^2-\sum_{|p|_\infty\le J}
                          \|(a_i)_{q_p}\|_{L^2_z}^2\right)^{1/2}.
\]
This uses only Parseval and \(\|P\|\le1\). The first term is finite in horizontal modes. In the vertical coordinate the retained \(a_i\) coefficients are piecewise constant for aligned cuboids. The static projection on each nonzero q is \(-D_q(0)\), with exponential kernel, first derivative and contact term. For \(q=0\) it retains just the vertical component. Thus the squared norms are elementary integrals, including at jumps by taking both open pieces. The norm of \(a_i\) uses exact material integrals. Sum squared column bounds to obtain \(\delta_A^2\). At fixed m, density of the refined basis and bounded invertibility of A allow arbitrarily small true residuals, for example by least squares. At fixed U the Parseval tail tends to zero with J. This bypasses any unproved convergence rate for a singular longitudinal multiplier on discontinuous fields.

Use the finite-rank operator on the whole space
\[
 \widetilde T(k)=H^{1/2} U C(k) \Phi^*\chi H^{-1/2}.
\]
If \(C_0\) bounds \(\|C(k)\|\) on the circle, then
\[
 \sup_{|k-k_0|\le R}\|T(k)-\widetilde T(k)\|_{\mathfrak S_2}
 \le \delta:=\sqrt{1+M}(1+M)M\,(\delta_K+C_0\delta_A).
\]
Indeed the two errors are the kernel truncation and \(A^{-1}(\Phi-AU)C\Phi^*\), each multiplied by the fixed factors. Apply the maximum principle to scalar functionals of the analytic error. The bound tends to zero with the indicated order of refinements. All Gram products of the finite output vectors \(H^{1/2}u_i\) and input vectors \(\chi H^{-1/2}\phi_i\) are computable by elementwise integration. This test handles cuboids aligned to the coordinate axes. For general rough coefficients one needs separate validated material integrals and approximation errors.

## 3. Tensor errors

Let L bound \(\|\widetilde T\|_{\mathfrak S_2}\) on the circle. Use common parameters in F and \(\widetilde F\), taking \(b=(L+\delta)d/(R-d)\), for example. In this section W denotes the positive filtering weight in the manuscript. We have
\[
 \|W^{-1}-\widetilde W^{-1}\|
 \le\eta^{-2}(2+2L+\delta)\delta=:\delta_W.
\]
Both inverses have norm at most one. Cauchy estimates bound the Hilbert–Schmidt norms of the kth Taylor coefficients of the approximation and its error by \(LR^{-k}\) and \(\delta R^{-k}\). Telescoping the three factors in each term of F and using the trace ideal inequality gives
\[
 \|F-\widetilde F_{\le J}\|_1
 \le c_*\,
 \frac{(2L+\delta)\delta+L^2\delta_W+L^2(s/R)^{2J+2}}
      {1-(s/R)^2}.
\]
This is a uniform additive error for all integrated polarization observables of norm at most one. It also bounds the integral of the matrix trace norm of \(\Lambda-\widetilde\Lambda_{\le J}\), by testing with the pointwise matrix sign as a bounded multiplication operator. Nonzero upper bounds on the order tails can therefore be included even when selecting a set after computing the approximation.

## 4. Pole enclosures and templates

If \(I-\widetilde T\) is invertible on a contour in the disk with
\[
       \delta\sup_{\rm contour}\|(I-\widetilde T)^{-1}\|<1 ,
\]
then \(I-T\) has the same total characteristic multiplicity inside. The contour must bound a region of analyticity contained in the disk. Indeed the linear homotopy remains invertible on the contour. Choose a common finite-rank orthogonal projection onto an approximate range of the homotopy operators, with complementary compression norm below \(1/2\) on the compact region. This is possible by compactness of the operators and a finite cover in operator norm. The complementary block is invertible everywhere and the remaining Schur determinant has constant winding number. At the finite-rank endpoint use the Gram space of its input and output vectors to compute the determinant and the inverse norm, adjoining the identity on the complement. For an inverse-norm bound one can cover the contour by small arcs about regular sample points and use the analytic derivative bound and the inverse identity.

For a test requiring only three real frequencies in the finite-rank solves, let \(\mu\) bound \(\|(I-\widetilde T(k_0))^{-1}\|\) with \(\mu\delta<1\). Define
\[
 Z(w)=(I-T(k_0))^{-1}(T(k_0+w)-T(k_0))
\]
and let \(\widetilde Z\) use the approximation throughout. These act on the energy-normalized vector \(h=H^{1/2}E\). On the circle
\[
 \|\widetilde Z\|\le 2\mu L,\qquad
 \|Z-\widetilde Z\|
 \le 2\mu\delta(1+\mu L)/(1-\mu\delta)=:\delta_Z.
\]
The latter follows by the inverse identity and \(\|(I-T(k_0))^{-1}\|\le\mu/(1-\mu\delta)\). Both maps vanish at zero. With \(q=d/R,\ p=t/R\), the real central difference
\(Y=(\widetilde Z(t)-\widetilde Z(-t))/(2t)\) satisfies
\[
 \sup_{|w|\le d}\|Z(w)-wY\|
 \le \tau:=2\mu L\left(\frac{q^2}{1-q}+\frac{q p^2}{1-p^2}\right)
                           +\delta_Z q .
\]
The last term uses Schwarz's lemma on the error after pairing with unit vectors. Select any explicitly normalized template v in energy-normalized coordinates. Define
\[
 \rho=d\|(I-vv^*)Y\|+\tau,\qquad a=v^*Yv,\qquad
 e=\tau+(d\|v^*Y\|+\tau)\rho/(1-\rho).
\]
When \(\rho<1\), the rank-one proof in §4 of the manuscript applies to \(I-Z(w)\). In particular \(|a|d>1+e\) proves a unique simple continuous pole in the disk with all energy-fraction errors at most \(\rho\) from v. This sufficient test can fail even with very small projection error. The contour test for counts has no single-template requirement.
