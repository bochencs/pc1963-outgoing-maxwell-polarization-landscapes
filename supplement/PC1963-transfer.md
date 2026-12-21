# A continuous three-layer certificate with wider horizontal cuts

This separate example uses the same observation cell, radiation condition and electric reflection sector \((+,-,-)\) as §6 of PC1963. The geometry differs slightly. Each of the three layers has \(J\times J\) equal square tiles. Shrink each tile **only horizontally** about its center by the factor \(1-\sigma\). The fixed gaps between layers already separate the tiles vertically. The resulting \(3J^2\) grains have index N, and the remaining space is vacuum. Their volume fraction is \(0.44(1-\sigma)^2\).

Each row gives one simple outgoing pole of the sector in the closed disk with center \(k_*\) and radius d, with no other pole there. Each applies throughout \(0<\sigma\le\sigma_{\max}\). C and O denote fractions of the total electric energy in the central layer and in **each** outer layer. Q is the quality factor. Y denotes the y-polarized fraction, and I denotes the fraction of total energy odd under intragrain inversion in the central layer alone. The low-index rows test confinement. High Q occurs in the high-index rows.

| N | J | \(\sigma_{\max}\) | \(k_*\) | d | C below | O above | Q above | Y above | I above |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3.4 | 3 | .004 | \(.574-.156i\) | .046 | .0094 | .425 | 1.30 | .802 | .0029 |
| 4 | 3 | .003 | \(.496-.116i\) | .024 | .0091 | .439 | 1.68 | .818 | .0030 |
| 5 | 3 | .002 | \(.401-.075i\) | .019 | .0095 | .448 | 2.03 | .829 | .0027 |
| 8 | 5 | .0005 | \(.254-.0296i\) | .01 | .0076 | .472 | 3.08 | .896 | .0042 |
| 20 | 5 | .0001 | \(.1024-.00475i\) | .003 | .0079 | .473 | 6.41 | .884 | .0038 |
| 40 | 7 | .00001 | \(.05121-.00119i\) | .0008 | .0066 | .488 | 12.6 | .952 | .0050 |
| 200 | 9 | \(10^{-8}\) | \(.010248-.00004771i\) | .000003 | .0059 | .496 | 101 | .998 | .0057 |
| 1024 | 11 | \(10^{-10}\) | \(.002001625-.00000182i\) | .00000015 | .0059 | .497 | 507 | .999 | .0057 |

The companion `PC1963-transfer.py` uses python-flint at 128 bits. It encloses explicit one-dimensional transfer functions on whole subintervals. No spatial modes of the Maxwell pencil are dropped.

## 1. Eliminate all nonzero horizontal orders

Use \(t=11/75\), \(b=1-2t\), \(U=[0,t]\cup[b,1]\). Let G contain the full layers at \(|z|\in U\), and write \(\Theta\) for the indicator on G of the removed horizontal strips. Normalized horizontal order zero identifies isometrically with a scalar on U, by multiplying by \(e_y/\sqrt8\) and continuing oddly. Use o for this component. Write \(m=N^2-1\), \(K=|k_*|+d\).

Averaging over translations of the horizontal array is a projection commuting with the material, the sector and the volume pencil. Its orthogonal complement has no horizontal zero order. It has no pole throughout the disk, since \(NK<\pi\) makes the dynamic part of the high-order volume operator strictly smaller than one after multiplication by m, and the static term has positive sign in the pencil compressed to the material. The compression preserves multiplicity by triangular elimination. On the translation-invariant space the nonzero orders, denoted by h, have horizontal lengths at least \(q=J\pi\).

Let \(B_h=I-mD_h(k)\) on the complete layers and \(R_h=B_h^{-1}\). On the vertical line before restriction, the multiplier of \(B_h\) is \(N^2\) on longitudinal vectors and \(1-F\) on transverse vectors, with \(|F|\le\delta=mK^2/(q^2-K^2)<1\). Use
\[
 |1-F|^2\le(1+\delta)\operatorname{Re}(1-F).
\]
This follows by expanding both sides and using \(|F|\le\delta\). It implies after restriction that
\[
 \operatorname{Re} B_h\ge(1-\delta)I+mP_h,\qquad
 \operatorname{Re}R_h\ge N^{-2}I ,
\]
where \(P_h\) denotes the compressed longitudinal projection. For the second inequality use \(\|B_hw\|^2\le N^2\operatorname{Re}\langle w,B_hw\rangle\). Put
\[
 C_0=\frac1{1-\delta}+\frac{1+\delta}{N^2}<2.
\]
The same multiplier estimate gives
\[
 \|w\|^2+N^{-2}\|B_hw\|^2
 \le C_0\operatorname{Re}\langle w,B_hw\rangle.                 \tag{1}
\]
These inequalities also hold after restricting to one layer or to the identity on o.

For a pole field set \(a=\Theta E\), \(x=(I-\Theta)E\) on G and \(w=R_h a_h\). Write y for the scalar zero order of E on U. Since \(x+a=mD x\),
\[
 x_h=-w,\qquad x_o=y-a_o,\qquad
 \Theta(a_o+w)=\Theta y .
\]
Thus \(a=[\Theta(P_o+R_h)\Theta]^{-1}\Theta y\) on the holes, with \(P_o\) the projection onto o and \(R_h\) extended by zero there. The compressed inverse exists by strict coercivity. All maps are analytic in the disk.

A useful sharper estimate uses the symmetry of the square holes. Put
\[
 \theta=1-(1-\sigma_{\max})^2,\qquad
 \mu=\theta^2+\frac{N^2+1+\delta}{2}\theta(1-\theta).
\]
For any zero-order test z and arbitrary pair \(a_o,w\),
\[
 |\langle a_o+B_hw,\Theta z\rangle|^2
 \le \mu\|z\|^2 A,\qquad
 A=\|a_o\|^2+\operatorname{Re}\langle w,B_hw\rangle .      \tag{2}
\]
Indeed on the full line apply weighted Cauchy–Schwarz with the Hermitian part of the multiplier. The dual weights are one at order zero, \(N^2\) longitudinally and at most \(1+\delta\) transversely by the scalar inequality. For actual removed fraction \(\theta'\le\theta\), the zero and high powers of \(\Theta z\) are \((\theta')^2\|z\|^2\) and \(\theta'(1-\theta')\|z\|^2\). The longitudinal power on the high orders is at most half the latter. The multiplier for a y-polarized input has squared projected norm factor \(q_y^2/(q_x^2+q_y^2+\zeta^2)\). Pair the horizontal coefficients under interchange of x and y, using the equal square mask. Both powers increase up to \(\theta<1/2\). This proves (2), also for a single layer by zero extension.

Since \(a=a_o+B_hw\) is supported in the holes, we get
\[
 A=\operatorname{Re}\langle a,\Theta y\rangle\le\mu\|y\|^2,\qquad
 \|a_o\|\le\mu\|y\| .
\]
Thus \(a_o=T(k)y\) for an analytic map of norm at most \(\mu\).

## 2. Count by the exact outgoing boundary equation

On the positive half the zero order solves
\[
 y''+k^2 n(z)^2y=mk^2 a_o,\qquad y(0)=0,\qquad y'(1)=ik y(1),
\]
where \(n=N\) on U and one in the intervening vacuum, with zero extension of \(a_o\) there. This follows from the outgoing scalar kernel. Choose slope one at zero. Let u be the homogeneous solution with the same initial data. Let v be the homogeneous solution with \(v(1)=1,v'(1)=ik\). If V is the forward initial-value integration operator for the differential equation, then
\[
 y_U=u_U+mk^2 V_{U,U}T(k)y_U,\qquad
 F_g(k)=F(k)+mk^2\int_U v(z)a_o(z)\,dz,\quad F=u'(1)-ik u(1).
\]
The last identity follows by integrating the derivative of \(v y'-v'y\).

Write \(u_+(z;s)\) for the homogeneous initial solution obtained with hyperbolic transfer at nonnegative real s. On a segment of length l and index n the positive transfer matrix is
\[
 \begin{pmatrix}\cosh(nsl)&\sinh(nsl)/(ns)\\ns\sinh(nsl)&\cosh(nsl)\end{pmatrix}.
\]
Its coefficients majorize the absolute Taylor coefficients of the ordinary transfer with cosine, sine and a negative lower-left entry. Products retain that property. Write \(z_*=NK\), \(S(l)=\sinh(z_*l)/z_*\). Use the following bounds on the initial-value operator, with c the central interval and Vc denoting the vacuum interval:
\[
 H_c=t S(t)/\sqrt2,\qquad
 H^2=H_c^2+2t^2[u_+(1;K)^2+S(2t)^2],\qquad
 H_v=\sqrt{t(b-t)}\,u_+(b;K).
\]
They bound \(\|V_{c,U}\|,\|V_{U,U}\|,\|V_{\mathrm{Vc},U}\|\), respectively. Use the Hilbert–Schmidt norm on each triangular or rectangular integration region. For two points in different intervals, starting with unit slope earlier only increases the positive transfer bound.

Set \(g=mK^2\), \(E_*=gH\mu<1\). Hence the initial-value equation on U is uniquely solvable, including at the frequencies being tested. Slope zero gives only the zero solution. Write \(l_c,h_c\), \(l_b,h_b\) for bounds from below and above on the respective norms of u on the two intervals of U, and \(h_v\) for its vacuum upper bound. Write \(l=(l_c^2+l_b^2)^{1/2}\), \(h=(h_c^2+h_b^2)^{1/2}\), and let \(h_*\ge\|v\|_{L^2(U)}\). Thus
\[
 l/(1+E_*)\le\|y_U\|\le h/(1-E_*).
\]
The script encloses these norms at the center by partitioning each segment into 256 intervals and evaluating the whole interval with balls. For motion within the disk, bound the additional pointwise error by the difference between the positive transfers at K and \(|k_*|\), evaluated at the segment end. This follows termwise from \(|k^j-k_*^j|\le K^j-|k_*|^j\). For v start at the right endpoint and use initial positive data \((1,s)\) in the reversed coordinate.

With \(F_+(s)=u_+'(1;s)+s u_+(1;s)\), the script verifies
\[
 d|F'(k_*)|>|F(k_*)|+F_+(K)-F_+(|k_*|)-dF_+'(|k_*|)
         +g h_*\mu h/(1-E_*).
\]
The three terms involving \(F_+\) bound the Taylor remainder after degree one about \(k_*\), by the binomial expansion. Rouché comparison with \((k-k_*)F'(k_*)\) gives a single simple zero of \(F_g\). In particular Q is at least \((\operatorname{Re}k_*-d)/[2(d-\operatorname{Im}k_*)]\).

To check multiplicity in the original volume equation, add an arbitrary right-hand side f to \(E=mDx\). Now y denotes the zero order of \(mDx\). One has \(x_h=R_h f_h-w\), \(x_o=y+f_o-a_o\) and the hole equation has additional input \(\Theta(f_o+R_h f_h)\). The ODE gains \(-mk^2 f_o\) on U. The same initial-value inverse is analytic. The only scalar division is by \(F_g\) when solving for the slope at zero. Its zero produces a nontrivial kernel of dimension one and a simple pole of the inverse. The residue has rank one. This proves simplicity for the Maxwell pencil.

## 3. Localize the electric energy

Temporarily normalize \(\|y_U\|=1\). The initial-value estimates imply
\[
 c_-:=l_c(1-E_*)/h-gH_c\mu\le\|y_c\|\le
 c_+:=h_c(1+E_*)/l+gH_c\mu,\qquad
 \|y_{\mathrm{Vc}}\|\le v_+:=h_v(1+E_*)/l+gH_v\mu.
\]
Measure energy in units of \(N^2\). The energy in G, including the holes, is
\[
 D_G=\|x\|^2+N^{-2}\|a\|^2
 =1-2A+\|a_o\|^2+\|w\|^2+N^{-2}\|a\|^2.
\]
Consequently \(1-2\mu\le D_G\le1\), by (1). Outside G the high static term is bounded in field norm by \(\sqrt{m A}\), because \(m\langle w,P_hw\rangle\le A\) and the ambient longitudinal multiplier is an orthogonal projection. The high dynamic term is at most \(\delta\sqrt{A/(1-\delta)}\). They are orthogonal to the zero order after summing the high terms. The energy outside G is therefore at most
\[
 D_v=\frac{v_+^2+\mu(\sqrt m+\delta/\sqrt{1-\delta})^2}{N^2}.
\]
In particular the y-polarized fraction is at least \((1-\mu)^2/(1+D_v)\), by retaining just the scalar zero order of the material-supported field x.

For the central layer, split \(B_h\) into its central and outer blocks. The cross block from both outer layers has norm at most
\[
 \xi=\sqrt2\,m\frac{2q^2+K^2}{4\nu^2}\exp[-\nu(b-t)],\qquad
 \nu=\sqrt{q^2-K^2}.
\]
Indeed at length \(a'\ge q\), write \(\kappa=\sqrt{(a')^2-k^2}\), with \(\operatorname{Re}\kappa\ge\sqrt{(a')^2-K^2}\). Away from the contact the dyadic kernel is a constant matrix times \(e^{-\kappa|z-z'|}\). In coordinates along the horizontal wavevector and the vertical axis, its two-by-two block is rank one with norm \((|\kappa|^2+(a')^2)/(2|\kappa|)\). The transverse entry has modulus \(|k|^2/(2|\kappa|)\). Integrating the separated exponentials contributes at most \(e^{-\operatorname{Re}\kappa(b-t)}/(2\operatorname{Re}\kappa)\) from either outer interval. The resulting bound decreases with \(a'\). Combining both inputs gives the stated factor \(\sqrt2\).

Write \(p=B_{cc}w_c\) and \(r=a_{h,c}-p\), with \(\|r\|\le e=\xi\sqrt{\mu/(1-\delta)}\). Here c as a spatial subscript includes both halves of the central layer. Put
\[
 A_c=\|a_{o,c}\|^2+\operatorname{Re}\langle w_c,p\rangle .
\]
The support equation gives \(\operatorname{Re}\langle a_{o,c},y_c\rangle=A_c+\operatorname{Re}\langle w_c,r\rangle\). By (1), the sum \(\|a_{o,c}\|^2+\|w_c\|^2+N^{-2}\|a_c\|^2\) is at most \((\sqrt{C_0 A_c}+e/N)^2\). Thus the central energy is bounded above by
\[
 c_+^2-(2-C_0)A_c+2e[(1-\delta)^{-1/2}+\sqrt{C_0}/N]\sqrt{A_c}+e^2/N^2 .
\]
Maximizing the quadratic and restoring the normalization gives
\[
 C\le C_*=
 \frac{c_+^2+e^2\left(\frac{[(1-\delta)^{-1/2}+\sqrt{C_0}/N]^2}{2-C_0}+N^{-2}\right)}
 {1-2\mu},\qquad O\ge\frac{1-C_*-D_v/(1-2\mu)}2.
\]
Symmetry gives equal outer energies.

For the centered odd component in the central grains, apply (2) restricted to that layer with \(a_{o,c}\) and \(w_c\). The term \(a_{h,c}=p+r\) adds at most \(e\sqrt\theta\|z\|\) in the dual pairing. It follows that
\[
 \|a_{o,c}\|\le\sqrt{\mu A_c}+e\sqrt\theta,\qquad
 A_c\le(\sqrt\mu c_++e/\sqrt{1-\delta})\sqrt{A_c}+e\sqrt\theta c_+ .
\]
Let B be the positive root for \(\sqrt{A_c}\) in the latter quadratic equality. Then
\[
 I\ge\frac{(c_- -\sqrt\mu B-e\sqrt\theta)^2}{1+D_v},
\]
where the script checks positivity before squaring. Indeed the central scalar order \(x_{o,c}\) is odd under position inversion in every full central tile in a fixed Cartesian frame. The orthogonal odd projection of the material-supported x stays supported in the grains. Its norm dominates that of \(x_{o,c}\) since the latter projection has range contained in the odd subspace.

These quantitative bounds concern this horizontally periodic geometry with equal tile masks. They give no claim about errors of a far-field dipole calculation or localization in a random ensemble.
