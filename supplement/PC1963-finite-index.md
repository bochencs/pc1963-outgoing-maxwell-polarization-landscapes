# A finite-index certificate for the continuous three-layer problem

This supplement makes the estimates of the continuous symmetric example explicit. It bounds the exact Maxwell pencil by scalar arithmetic. It uses no spatial truncation.

Use the 27-grain geometry, the electric reflection sector \((+,-,-)\), and the energy normalization on the whole cell from §6 of PC1963. In each row of the table the index N is fixed. Each grain is shrunk about its center by \(1-\sigma\) with \(0<\sigma\le\sigma_{\max}\). These shrinkages give very small but strictly positive separations within each layer. The two wide vacuum gaps between layers remain fixed. The total filling fraction is \(0.44(1-\sigma)^3\).

| N | \(\sigma_{\max}\) | central fraction below | each outer fraction above | quality factor above | template TV below |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 25 | \(10^{-9}\) | 0.025 | 0.485 | 8 | 0.109 |
| 60 | \(10^{-10}\) | 0.0097 | 0.494 | 26 | 0.033 |
| 200 | \(10^{-11}\) | 0.0083 | 0.495 | 100 | 0.022 |
| 1024 | \(10^{-13}\) | 0.0070 | 0.496 | 539 | 0.011 |

For each row there is exactly one simple pole of the sector on the closed disk of §6. The column TV bounds the total variation distance between the normalized electric intensity and a single real-frequency prediction. This uses the supremum-over-sets convention and also applies to any specified local polarization measurement admitting outcomes that sum to identity. The script `PC1963-finite-index.py` uses python-flint ball arithmetic at 144 bits to enclose the bounds below. All comparisons in the script use balls.

## 1. Scalar constants

Let \(U=[0,t]\cup[b,1]\), \(t=11/75\), \(b=1-2t\), \(H=|U|=3t\). The odd horizontal zero order is identified isometrically with \(L^2(U)\). A function on U has physical amplitude divided by \(\sqrt8\) after odd extension and horizontal normalization. Let \(L\) have kernel \(\min(z,z')\) on U, and let \(\psi\) be its positive unit first eigenfunction with eigenvalue \(\lambda=\alpha^{-2}\). The physical embedding of \(\psi\) is denoted by \(\phi\).

As in §6, the first root is given by
\[
 (\tan(\alpha t)+\alpha(b-t))\tan(\alpha(1-b))=1 .
\]
The script brackets this root by signs on an interval where the left side is strictly increasing. Before normalization the two parts of the eigenfunction are \(\sin(\alpha z)/\alpha\) and \(A\cos(\alpha(1-z))\), with \(A=\cos(\alpha t)/(\alpha\sin(\alpha(1-b)))\). Write \(F\) for the central squared fraction in \(\psi\), and \(P_*=\psi(1)/\sqrt8=\|\phi\|_\infty\). Define
\[
 Z=\int_U z^2\,dz,\qquad p=\langle z,\psi\rangle=\lambda\psi(1),
 \quad q=(Z-p^2)^{1/2},\quad
 \ell=\int_U z\,dz-\lambda .
\]
The identity for p follows by evaluating \(L\psi\) at one. On the complement of \(\psi\), \(\|L\|\le\ell\), since \(L\) is positive of trace \(\int_U z\,dz\). Indeed factor its kernel as \(\int_0^1 1_{u<z}1_{u<z'}\,du\).

Put
\[
 m=N^2-1,\quad c=\alpha^4 p^2/2,\quad k=\alpha/N,
 \quad d=2c/N^2,\quad K=k+d,\quad \gamma=2c/(\alpha N).
\]
Here k denotes the real probe, and \(k+w\) the variable frequency with \(|w|\le d\). The definition of c includes the factor of two relating half and full odd coordinates. Suppress the polarization label on the zero order. The complete-layer odd kernel at frequency \(x\) is
\[
 D_o(x;z,z')=x\sin(x l)e^{ixh},\qquad l=\min(z,z'),\quad h=\max(z,z').
\]
Its first terms are \(x^2 L+ix^3 zz^*\). Define
\[
 f(x)=x(e^{2x}-1)/2,\qquad j(x)=f(x)-x^2-x^3 .
\]
By expanding the sine and exponential absolutely, the coefficient of each power is bounded in absolute value by \(l\) times the corresponding coefficient of \(f\). This uses \(l^{2a+1}h^b\le l\). Hence the remainder beyond the cubic is dominated by the kernel \(l j(k)\) at the probe and its increment by \(l[j(K)-j(k)]\) throughout the disk. For the increment use \(|(k+w)^a-k^a|\le K^a-k^a\). Absolute kernel domination by \(L\) bounds the operator norm by the same scalar times \(\lambda\).

## 2. Complete-layer response

Retain \(B=I-mD(k)\), \(R=B^{-1}\), \(Q=Rm[D(k+w)-D(k)]\) on the complete layers G. Write o for the odd horizontal zero order and h for the remaining orders. On h the full-line multiplier gives
\[
 B_h\ge b_h I+mP|_h,\qquad b_h=1-mk^2/(\pi^2-k^2)>0,\qquad B_h\le N^2 I,
\]
where P is the compressed static longitudinal projection. On o, \(\operatorname{Re}B_o\ge N^{-2}I\) by the pointwise kernel bound for the real part in §6. Split o into \(\psi\) and its orthogonal complement. Define
\[
 \beta=(1-mk^2\ell-\epsilon)^{-1},\quad \epsilon=m\lambda j(k),\quad
 x=mk^3pq+\epsilon,\qquad
 \Delta=(1+\gamma)/N^2+\epsilon+\beta x^2 .
\]
On the complement, the cubic term is skew-Hermitian at the real center. The Hermitian part of the complementary block is therefore at least \((1-mk^2\ell-\epsilon)I\), so the inverse norm is at most \(\beta\). Both off-diagonal norms are at most x. The scalar Schur complement differs from \(-i\gamma\) by at most \(\Delta\), since \(mk^3p^2=(1-N^{-2})\gamma\). The script verifies \(\Delta<\gamma\). The inverse block formula gives the following entrywise bounds on the block norms of \(R_o\):
\[
 \begin{pmatrix}r&u\\u&s\end{pmatrix},\qquad
 r=(\gamma-\Delta)^{-1},\quad u=r x\beta,\quad s=\beta+\beta x u.
\]
In particular \(\|R_o\|\le r+u=R_*\) as \(s<r\). Also
\[
 T=N(1+mk^3 Z+\epsilon),\qquad \operatorname{Re}R\ge T^{-2}I.
\]
Indeed \(0\le I-mk^2 L\le I\), so \(\|B_o\|\le T/N\). Use \(\operatorname{Re}R_o=R_o^*(\operatorname{Re}B_o)R_o\) and the high-order estimate.

Define
\[
 d_2=m(K^2-k^2),\quad d_3=m(K^3-k^3),\quad d_4=m\lambda[j(K)-j(k)],
\]
\[
 h_0=md^2\lambda+2d/(\alpha N)+d_3p^2+d_4,\quad
 h_1=d_3pq+d_4,\quad h_2=d_2\ell+d_3q^2+d_4 .
\]
These bound the respective 00, off-diagonal and 11 blocks of \(m[D_o(k+w)-D_o(k)]-(2Nw/\alpha)\psi\psi^*\). Here \(2d/(\alpha N)\) comes from using \(N^2\) instead of m in the linear term. Since \(|2Nw/\alpha|\le2\gamma\) and \(|(R_o)_{00}-i/\gamma|\le r\Delta/\gamma\), the following quantities bound the four blocks of \(Q_o-(iN^2w/c)\psi\psi^*\):
\[
 a_{00}=r(h_0+2\Delta)+u h_1,\qquad a_{01}=r h_1+u h_2,
\]
\[
 a_{10}=u(2\gamma+h_0)+s h_1,\qquad a_{11}=u h_1+s h_2 .
\]
In particular \(Q_*=2+\sum a_{ij}\) bounds \(\|Q_o\|\). The high-order increment before \(R_h\) has norm at most
\[
 g=\frac{d_2\pi^2}{(\pi^2-K^2)(\pi^2-k^2)}.
\]
This follows by subtracting the transverse full-line multipliers at the two frequencies. The resulting majorant decreases with squared Fourier length above \(\pi^2\).

## 3. Uniform defect estimate

Write \(\Theta\) for the indicator of removed material in G. Let \(v=(24H\sigma_{\max})^{1/2}\) **denote a bound on the square root of the removed volume**. Indeed \(|G|=8H\), and the lost fraction is at most \(3\sigma\). Put \(S=I-\Theta+\Theta/N\) and \(J=\Theta R\Theta\) on the hole space. Then \(\operatorname{Re}J\ge T^{-2}I\). The real-center inverse and the disk increment in energy coordinates are
\[
 R_g=[I-(R-I)J^{-1}\Theta]R,\qquad
 Q_g=S[I-(R-I)J^{-1}\Theta]Q(I-\Theta).
\]
Both follow by multiplying the factors using \(B_g=B[I+(R-I)\Theta]\).

Let
\[
 D_*=mk^2\sqrt{H/8},\qquad D_1=m[f(K)-f(k)]\sqrt{H/8},\qquad
 Q_\infty=D_1+D_*Q_* .
\]
These first two constants bound the odd kernel maps \(mD_o(k)\) and \(m[D_o(k+w)-D_o(k)]\) from spatial \(L^2\) to \(L^\infty\) and from \(L^1\) to \(L^2\). Use the real-center estimate \(|k\sin(kl)e^{ikh}|\le k^2\) and the coefficientwise estimate above. The factors \(\sqrt H\) and \(1/\sqrt8\) come from positive-half integration and spatial normalization. Use the adjoint kernel for the second mapping direction. Thus \(\|Q_o\|_{2\to\infty}\le Q_\infty\) by \(Q_o=m\Delta D_o+mD_o(k)Q_o\).

For \(t'=J^{-1}y\) let \(a=\operatorname{Re}\langle t',Rt'\rangle\). Then \(\|t'\|\le T\sqrt a\), \(\sqrt a\le T\|y\|\), and \(\|(Rt')_h\|\le\sqrt{a/b_h}\). Define
\[
 \xi=R_*D_*vT,\qquad t_0=(\xi+\sqrt{\xi^2+4})/2,\qquad
 C=T/N+\sqrt{b_h^{-1}+(t_0+\xi)^2}.
\]
Since \(t'\) is supported in the holes, \(\|((R-I)t')_o\|\le R_*D_*v\|t'\|\le\xi\sqrt a\). Nonnegativity on the high orders gives \(a\ge\|t'_o\|^2-\xi\sqrt a\|t'_o\|\), so \(\|t'_o\|\le t_0\sqrt a\). The triangle inequality and \(St'=t'/N\) imply \(\|S(R-I)t'\|\le C\sqrt a\). For \(y=\Theta R_h z_h\), self-adjointness improves the estimate to \(\sqrt a\le\|z_h\|/\sqrt{b_h}\), by pairing \((Rt')_h\) against \(z_h\).

Consequently define
\[
 E=v[(1+CT)Q_\infty+R_*D_1],\qquad
 J_h=g[b_h^{-1}+C/\sqrt{b_h}],\qquad
 e_0=E+J_h vP_*,\qquad e_1=E+J_h.
\]
The contribution to \(Q_g\) from \(Q_o\) differs from \(Q_o\) by at most E. The term \(v R_*D_1\) covers input restriction to the material. The other two terms cover output weighting and the inverse correction, since \(\|\Theta Q_o\|\le vQ_\infty\). The high-order contribution to \(Q_g\) has norm at most \(J_h\), using the improved estimate for \(\sqrt a\). On input \(\phi\), the high-order contribution is at most \(J_h vP_*\) because \(\phi\) has zero high orders and \(\|\Theta\phi\|\le vP_*\).

## 4. Count and confinement

Use the decomposition into \(\phi\) and its entire orthogonal complement, now including the high orders. The bounds on the two columns of \(Q_o-(iN^2 w/c)\phi\phi^*\) extend to \(Q_g-(iN^2 w/c)\phi\phi^*\) by adding \(e_0,e_1\) respectively. Define
\[
 \eta=\frac{a_{10}+e_0}{1-a_{11}-e_1},\qquad
 e=a_{00}+e_0+(a_{01}+e_1)\eta .
\]
The script verifies a positive denominator and \(e<1\). The complement block of \(I-Q_g\) is invertible on the disk. Its scalar Schur complement differs from \(1-iN^2w/c\) by at most e. On the boundary the comparison modulus is at least one. Rouché gives a single simple pole with \(|w+id/2|\le ed/2\), so its quality factor is at least \((k-ed/2)/[(1+e)d]\). The complement component of the eigenfield has norm at most \(\eta\) when \(h=SE_G\) has norm one.

To include the vacuum outside G let \(r'=Q(I-\Theta)h\), \(t'=J^{-1}\Theta r'\), \(x=(I-\Theta)E_G\). Then \(x=(I-\Theta)h=r'-Rt'\) by the pencil and \(\Theta E_G=t'\). In particular \(\|x\|\le1\), \(\|x_h\|\le u_h:=\eta+vP_*\). We have \(r'_h=R_h z_h\) with \(\|z_h\|\le g u_h\). The previous estimates and the triangle inequality for the norm induced by \(\operatorname{Re}R\) give
\[
 \sqrt a\le TvQ_\infty+g u_h/\sqrt{b_h}.
\]
Apply the \(B_h^{1/2}\) norm to \(x_h=r'_h-(Rt')_h\). The two terms have norms at most \(g u_h/\sqrt{b_h}\) and \(\sqrt a\) respectively. Since \(B_h\ge mP|_h\), and the static full-space operator is an orthogonal projection,
\[
 m\|P_{\Omega\setminus G,G}x_h\|
 \le\sqrt m\,[TvQ_\infty+2g u_h/\sqrt{b_h}].
\]
The high dynamic contribution has norm at most \(mK^2u_h/(\pi^2-K^2)\). The odd zero-order kernel between U and \([t,b]\) is bounded by \(m K^2 e^{2K}\min(z,z')\). Its Hilbert–Schmidt estimate uses
\[
 W^2=(b-t)t^3/3+(1-b)(b^3-t^3)/3 .
\]
Thus the exterior to interior energy norm ratio is bounded by
\[
 L_*=
 \frac{m K^2 e^{2K}W+mK^2u_h/(\pi^2-K^2)
 +\sqrt m\,[TvQ_\infty+2g u_h/\sqrt{b_h}]}{N}.
\]
The central fraction is at most \((\sqrt F+\eta)^2\), by restricting the field decomposition to the central layer. By symmetry each outer fraction is at least \([1-(\sqrt F+\eta)^2-L_*^2]/2\).

## 5. One real probe

Take the physical embedding of z on U as the source, so \(\|f_{\rm src}\|=\sqrt Z\) and \(\|f_{\rm src}\|_\infty\le1/\sqrt8\). This is proportional to the source in §6. The template is \(S R_g f_{\rm src}\), normalized and extended by zero off G. By the real-center kernel bound \(\|R f_{\rm src}\|_\infty\le 1/\sqrt8 + D_* R_*\sqrt Z\). The norm of \((S R_g-R) f_{\rm src}\) is at most
\[
 E_f=v(1+CT)(1/\sqrt8+D_*R_*\sqrt Z).
\]
The first scalar diagonal entry of \(R_o\) has modulus at least \(1/(\gamma+\Delta)\) by the Schur estimate. The angle sine between the predicted field and \(\phi\) is therefore at most
\[
 \eta_f=\frac{u p+s q+E_f}{p/(\gamma+\Delta)-u q-E_f}.
\]
The denominator is positive in all four cases. The difference in expectation of any positive contraction for two unit vectors is bounded by their angle sine. On G compare the normalized true and predicted fields separately with \(\phi\). Adding the exterior intensity alters any normalized local measurement by at most \(L_*^2\), since the exterior and interior have disjoint support. This proves the total variation bound \(\eta+\eta_f+L_*^2\).
