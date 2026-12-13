# Model equations

Equations follow the current manuscript in display order. Parentheses use manuscript numbers; legacy IDs identify source history only.

## Equation (1)

$$
\Delta_a(\mathbf{x},e)=BeF_a(\mathbf{x})+b_a+\psi_aPr(\mathbf{x})-c_a
$$
## Equation (2)

$$
\frac{dx_a}{dt}=x_a(1-x_a)\Delta_a(\mathbf{x},e)
$$
## Equation (3)

$$
\frac{de}{dt}=\rho e(1-e)+\gamma A(\mathbf{x})(1-e)-\theta e\left[1-\mu A(\mathbf{x})\right]
$$
## Equation (4)

$$
P_H=\max_a P_{H,a},\quad\mathcal{B}=\underset{a}{\operatorname{argmax}}\,P_{H,a},\quad P>P_H
$$
## Equation (5)

$$
\mathbf y^+=\mathbf y_H-\xi\mathbf v,\qquad\xi\le\frac{e_H-e_{\mathrm{crit}}}{v_e}\quad(v_e>0)
$$
## Equation (6)

$$
S_T=\mathbf1\!\left\{\min_{t\in[t_s,T]}e(t)\ge e_{\mathrm{crit}}\right\}\,\mathbf1\!\left\{\|\mathbf y(T)-\mathbf y_H\|_\infty\le\varepsilon\right\}
$$
## Equation (7)

$$
\begin{aligned}\xi^*_{\mathbf{v},T}&=\sup\{\xi\in[0,\xi_{\max}]:S_T(\xi;\mathbf{v})=1\},\\\xi_{\max}&=\min_{j:v_j>0}\frac{y_{H,j}}{v_j}.\end{aligned}
$$
## Equation (8)

$$
\tau_{\mathrm{rec}}=\inf\{t-t_s:\|\mathbf y(u)-\mathbf y_H\|_\infty\le0.03\ \forall u\in[t,T]\}
$$
## Equation (9)

$$
g_\delta(z)=\begin{cases}(\delta^z-1)/(\delta-1),&\delta>0,\ \delta\ne1,\\z,&\delta=1.\end{cases}
$$
## Equation (10)

$$
\chi_a=\frac{R_a}{d_a}
$$
## Equation (11)

$$
m_{ab}=(1-\kappa)\frac{\chi_a}{\chi_a+\chi_b}+\frac{\kappa}{2}
$$
## Equation (12)

$$
G_{ab}=g_\delta(\chi_a+\chi_b)-g_\delta(\chi_a)-g_\delta(\chi_b)
$$
## Equation (13)

$$
\begin{aligned}E_{ab}&=x_ag_\delta(\chi_a)+x_bg_\delta(\chi_b)+x_ax_bG_{ab},\\Q&=\frac12\sum_a\sum_b\nu_ad_a\Omega_{ab}E_{ab}.\end{aligned}
$$
## Equation (14)

$$
A(\mathbf{x})=\frac{Q(\mathbf{x})}{Q_{\mathrm{ref}}},\quad C=A(\mathbf{1}),\quad H(\mathbf{x})=\frac{A(\mathbf{x})}{C},\quad A=CH
$$
## Equation (15)

$$
r(\mathbf{x})=r_L+(r_H-r_L)x_M
$$
## Equation (16)

$$
F_a(\mathbf{x})=d_a\sum_b\Omega_{ab}m_{ab}\left[g_\delta(\chi_a)+x_bG_{ab}\right]
$$
## Equation (17)

$$
\begin{aligned}e^*(A)&=\frac{b(A)+\sqrt{b(A)^2+4\rho\gamma A}}{2\rho},\\b(A)&=\rho-\gamma A-\theta(1-\mu A).\end{aligned}
$$
## Equation (18)

$$
P_{H,a}=-\frac{Be_HF_a(\mathbf{1})+b_a-c_a}{\psi_ar_H},\qquad\psi_ar_H>0
$$
## Equation (19)

$$
J=\frac{\partial\mathbf{f}}{\partial(x_M,x_O,x_R,e)},\qquad\max_j\operatorname{Re}\lambda_j(J)<0
$$
## Equation (20)

$$
p_H=\frac{N_{\mathrm{high}}}{N_{\mathrm{slice}}}=\frac{848}{961}
$$
## Equation (21)

$$
\begin{aligned}f_{0,a}&=d_a\sum_b\Omega_{ab}m_{ab}g_\delta(\chi_a),\\L_{ab}&=d_a\Omega_{ab}m_{ab}G_{ab},\qquad\mathbf F=\mathbf f_0+L\mathbf x.\end{aligned}
$$
## Equation (22)

$$
\begin{aligned}W_{ab}&=\frac{\nu_ad_a\Omega_{ab}}2,\quad K=W\odot G,\\q_{1,a}&=\left(\sum_bW_{ab}+\sum_bW_{ba}\right)g_\delta(\chi_a),\\Q&=\mathbf q_1\cdot\mathbf x+\mathbf x^{\mathsf T}K\mathbf x,\\\nabla A&=\frac{\mathbf q_1+(K+K^{\mathsf T})\mathbf x}{Q_{\mathrm{ref}}}.\end{aligned}
$$
## Equation (23)

$$
\begin{aligned}J_{ab}&=\mathbf1_{a=b}(1-2x_a)\Delta_a+x_a(1-x_a)U_{ab},\\U_{ab}&=BeL_{ab}+\psi_aP(r_H-r_L)\mathbf1_{b=M},\\J_{ae}&=x_a(1-x_a)BF_a.\end{aligned}
$$
## Equation (24)

$$
\begin{aligned}J_{eb}&=[\gamma(1-e)+\theta\mu e]\frac{\partial A}{\partial x_b},\\J_{ee}&=\rho(1-2e)-\gamma A-\theta(1-\mu A).\end{aligned}
$$
## Equation (25)

$$
\lambda_a=(1-2x_a)\Delta_a,\qquad\lambda_e=J_{ee}\quad(\mathbf x\in\{0,1\}^3)
$$
## Equation (26)

$$
V_1(e)=e,\quad V_2(e)=\frac{e}{0.7+0.3e},\quad V_3(e)=0.5e+0.5e^2
$$
## Equation (27)

$$
S_i=\frac{\operatorname{Var}(\operatorname{E}[Y\mid X_i])}{\operatorname{Var}(Y)},\quad S_{T_i}=\frac{\operatorname{E}[\operatorname{Var}(Y\mid X_{-i})]}{\operatorname{Var}(Y)}
$$
## Equation (28)

$$
\begin{aligned}\chi_i&=R_{a(i)}/d_i,\qquad\frac{dx_i}{dt}=x_i(1-x_i)D_i,\\D_i&=Be\sum_{j\sim i}m_{ij}\left[g_\delta(\chi_i)+x_jG_{ij}\right]+b_{a(i)}+\psi_{a(i)}Pr-c_{a(i)},\\A_N&=\frac{1}{NQ_{\mathrm{ref}}}\sum_{\{i,j\}\in\mathcal E}E_{ij},\quad\bar x_a=\frac{1}{N_a}\sum_{i:a(i)=a}x_i.\end{aligned}
$$
## Equation (29)

$$
P_{H,a}^{\mathrm{mean}}=\frac{1}{N_a}\sum_{i:a(i)=a}P_{H,i},\quad P_H^{\mathrm{node}}=\max_i P_{H,i}
$$

## Initial environmental repair in the seed scan

The joint-plus-repair scenario sets `e(0) = e_L + 0.55 * (e_H - e_L)`; the corresponding joint-only scenario starts at `e_L`. Both assign a common initial participation share to all three roles. This changes the initial condition only. See `src/core/r_figure_protocol.py`, `generate`; the manuscript gives this definition inline without changing numbered equations (1)–(29).
