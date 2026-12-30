# 压力测试报告：Bounds on the largest shear modulus of isotropic two-phase composites with minimal bulk modulus

## 0. 总结判定与元数据

- **对定理（Theorem 1.1）的判定**：**成立（通过）**。在三维线弹性、各向同性两相 $(K_1,\mu_1)=(1,1)$、$(K_2,\mu_2)=(2,2)$、等体积分数 $f_1=f_2=1/2$ 且体积模量取 Hashin–Shtrikman 极小值 $K_*=24/17$ 的设定下，独立重推、符号计算、Sturm 精确根计数、30 位精度 ODE 积分、有限步合法层合构造以及反例搜索均一致支持 $1.4016272 \le M \le \frac{3557}{2536} \approx 1.40260252$。
- **对这份证明的判定**：**整体正确，有 3 处轻微缺口（均可补，且不影响主定理）**。上下界的核心论证（引理 2.1、引理 3.1–3.2、引理 4.1–4.2、命题 4.3、4.3 节试探场、引理 5.1–5.2、命题 5.3 及附录 A 多项式次解认证）逻辑链条完整、数值精确，未发现致命漏洞或计算错误。
- **最严重的三个问题（均为可补的轻微缺口，不破坏定理）**：
  1. **5.1 节体积分数连续性未给出证明或具体出处（位置：`manuscript.tex` 第 266 行，编号 4.1）**：文中以一句话断言“有效张量集合关于体积分数连续”从而由 $(C,S)\in\mathcal{P}$ 且 $\operatorname{tr}S=1/2$ 推出 $C\in\mathcal{G}$，未给证明也未指明引用定理。事实上，在 5.2 节 Stage 3 的有限步离散中，终端 $s=1/6$ 处状态精确等于 $\frac16 I$（$\operatorname{tr}S=1/2$ 精确成立），因此主定理并不需要该连续性；若保留一般陈述，只需补两行用纯相薄层调节体积分数的证明。
  2. **引理 5.2 减项步骤隐含步长上限 $\rho = 2p/\kappa \le 1$ 未明写（位置：`manuscript.tex` 第 291–293 行，编号 4.4）**：证明在 Removing 步直接取层合体积分数 $\rho = 2p/\kappa$，但未明写需 $|Z'-Z| \le \frac{\kappa}{2\sqrt{3}}$ 以同时保证 $\rho \le 1$ 与中间态迹 $\le 1-\kappa/2$。我们在例 E 中实测发现当 Stage 3 仅取 4 轮（$\tau_3 = 1/48$）时确实触发 $\rho > 1$；明确给出 $|Z'-Z| \le \frac{\kappa}{2\sqrt{3}}$（即取 $c_\kappa \ge 12\sqrt{3}/\kappa$）即可彻底补齐。
  3. **引理 3.1 第 1 步隐含 $a$ 可测（位置：`manuscript.tex` 第 128、138 行，编号 2.1）**：文中只写“Let $a$ be bounded and nonnegative”，遗漏了“measurable”（即 $a \in L^\infty(\mathbb{T})$），而后续 $a=\chi/t$ 是可测函数且第 2 步用到控制收敛定理，必须要求 $a$ 可测。
- **准确模型名称**：Gemini。
- **是否见过此问题**：未在本机打开任何其他项目或旧报告，亦未使用任何外部记忆替代独立检查；全部推导与程序均严格基于本次压缩包内的 `manuscript.tex`、`manuscript.pdf` 与 `code/` 从零独立完成。

---

## 1. 覆盖全部编号的总表

| 编号 | 被测对象 | 检查方式 | 代入的数与关键结果 | 程序名 | 判定 | 位置 (`manuscript.tex`) |
|---|---|---|---|---|---|---|
| 1.1 | $\mathcal{G}$ 定义、$M$ 可达性、周期与一般均匀化等价 | 手算 + 只读了证明 | $C_1 \le C_* \le C_2$ 有界闭 $\Rightarrow$ 紧致；HS 涂层球得 $(24/17, 123/88)\in\mathcal{G}$ 非空 | — | 通过 | L46–49, L72–76 |
| 1.2 | (2.2)：$\operatorname{tr}W=\chi_1$，$\langle W\rangle=I/6$ | 手算 + 程序 | 单次层合软相 $\operatorname{diag}(2/3,1/6,1/6)$、硬相 $\operatorname{diag}(-1/3,1/6,1/6)$；$32^3$ 误差 $5.55\times 10^{-16}, 2.78\times 10^{-17}$ | `test_part1_2.py`, `test_example_A.py` | 通过 | L78–81 |
| 1.3 | 引理 2.1 常数 $14/17, 18/17, 27/34, 216/17$ 及 (2.3) | 手算 + 程序 | 独立优化得 $\alpha=14/17, \beta=-18/17$；单层 $90/7=12.85714 > 12.79931$；双层 $12.75 > 12.74092$；$32^3$ 随机场 $12.84234 > 12.79956$ | `test_part1_2.py`, `test_example_A.py` | 通过 | L83–107 |
| 1.4 | 张量收敛 $\Rightarrow \|\chi_2 W\|\to 0$ | 手算 | 仅用 $I:C_*^{(n)}I \to I:C_*I = 216/17$，不需有限步各向同性 | — | 通过 | L109 |
| 2.1 | 引理 3.1 第 1 步：范数估计、连续延拓、伴随 | 手算 + 程序 | 2D 网格 $a=10^6$ 时 $\|(1+Ta)^{-1}T\|_2=0.9756\le 1$；隐含 $a$ 可测 | `test_part1_2.py` | 有缺口（可补） | L128–132 |
| 2.2 | 引理 3.1 第 2 步：椭圆方程、最大值点、$\langle mf\rangle=\langle F\rangle$、光滑逼近 | 手算 + 程序 | 光滑 $a$ 网格 $N=8,12,16$ 得 $\min m = 0.6082>0$；$a=0$ 占 70% 不影响一致椭圆性 | `test_part1_2.py` | 通过 | L134–138 |
| 2.3 | 引理 3.1 第 3 步：$r$ 界、$t$ 选取、$g=0$ | 手算 + 程序 | $\chi=0\Rightarrow 0\le 0$；$\chi=1\Rightarrow 0\le 0.8165$；$\kappa=0\Rightarrow 0.2011\le 0.8906$；$\kappa=-0.1$ 失败 | `test_part1_2.py` | 通过 | L140 |
| 2.4 | 引理 3.1 用于 $v=e\cdot We$ | 手算 + 程序 | $32^3$ 网格沿 $e_1$、$(1,1,1)/\sqrt3$ 及无理方向 $[1,\sqrt2,\pi]$ 比值 $0.1036, 0.1205, 0.1072 \ll 1$ | `test_example_A.py` | 通过 | L142 |
| 2.5 | 引理 3.2：$\delta$ 网、$6w_-$、归一化、$L^p$ 插值 | 手算 + 程序 | 优化得 $\max |W-\widehat W|/w_- = \sqrt6 \approx 2.4495 \le 6$（在 $(-t,-t,1+2t)$ 取到）；极限次序正确 | `test_part1_2.py` | 通过 | L147–152 |
| 3.1 | (4.1)–(4.3)：分解、正交性、$2/35$ | 手算 + 程序 | 单 Fourier 模 $|L(R)|^2=27/35, |h|^2=8/35, L(R):h=-2.08\times 10^{-17}, N=2/35$ | `test_part3_and_C.py` | 通过 | L158–169 |
| 3.2 | (4.4)：$T_4:E$ 为 Hessian、零拉格朗日、$\langle\det W\rangle$ | 手算 + 程序 | $L^3$ 逼近严格；$32^3$ 去混叠得 $\langle J\rangle=4.24\times 10^{-22}, \langle\det W\rangle-1/216=0$ | `test_example_A.py` | 通过 | L171–175 |
| 3.3 | (4.6) 一般公式与引理 4.1 两公式 | 程序（精确有理） | 3 组非对角随机有理 $W, h$ 精确差为 $0$，与定义差 $\le 1.67\times 10^{-16}$ | `test_part3_and_C.py` | 通过 | L177–193 |
| 3.4 | (4.7) 与引理 4.2 平方和 | 手算 + 程序 | $\operatorname{diag}(1,0,0), \operatorname{diag}(1/2,1/2,0), I/3$ 均取等 $\text{gap}=0$；内点 $(0.6,0.3,0.1)$ 严正 $3.918\times 10^{-4}$；去 $W\ge0$ 反例 $\text{gap}=-3.913$ | `test_part3_and_C.py` | 通过 | L197–214 |
| 3.5 | 命题 4.3：两相平均、$-11/3780, 5/252, 119/144$、替换误差 | 手算 + 程序 | 有理数精确复核全部常数，Hölder + $L^p$ 一致有界控 $o(1)$ | `test_part3_and_C.py` | 通过 | L216–229 |
| 3.6 | 4.3 节：试探场相容性、(4.9)–(4.11)、$E$ 平均 | 手算 + 程序 | $a=b=0\Rightarrow 3/2$（Voigt）；$b=0,a=-15/14\Rightarrow 79/56$；不需有限步各向同性 | `test_part3_and_C.py` | 通过 | L233–250 |
| 3.7 | (4.12) 与 $\eta=0, 1, 119/144$ 及单调性 | 手算 + 程序 | $\mu'(\eta)=\frac{8}{7(8\eta+11)^2}>0$；$\eta=0,119/144,1 \mapsto 123/88, 3557/2536, 1493/1064$ | `test_part3_and_C.py` | 通过 | L251–255 |
| 4.1 | $\mathcal{P}$ 定义、$\operatorname{tr}S=1/2\Rightarrow C\in\mathcal{G}$、$C_1\le C\le C_2$ | 手算 | 体积分数连续性未证/未引，但 Stage 3 有限步在 $s=1/6$ 精确 $\operatorname{tr}S=1/2$ 可绕开 | — | 有缺口（可补） | L261–266 |
| 4.2 | 引理 5.1 | 手算 + 程序 | 单层正/负倍数、双层残差 $\le 1.26\times 10^{-15}$；非 $n\otimes n$ 倍数残差 $0.7989$ 失败 | `test_part4_and_B_E.py` | 通过 | L268–277 |
| 4.3 | (5.2) 薄层公式与一致误差 | 手算 + 程序 | $\rho=10^{-1}\dots 10^{-4}$ 时 $\text{err}/\rho^2 \to 0.3461$，$N^T((1-\rho)A+\rho B)N \ge I_3$ 一致可逆 | `test_part4_and_B_E.py` | 通过 | L279–283 |
| 4.4 | 引理 5.2：加项、减项、中间状态、$c_\kappa$ | 手算 + 程序 | 2D/1D/迹近 1 测试残差 $\le 2.18\times 10^{-15}$；需明写 $|Z'-Z|\le\kappa/(2\sqrt3)$ 保 $\rho\le 1$ | `test_part4_and_B_E.py`, `test_example_D_and_5.py` | 有缺口（可补） | L285–294 |
| 4.5 | 阶段 1、2：去方向后秩、$s'p'\otimes p'$、步长 $3\tau/2$ | 手算 + 程序 | $s=1/2, 1/6$ 两端及例 E 全部合法，每轮精确 $sP_z \to (s-\frac32\tau)P_z$ | `test_part4_and_B_E.py` | 通过 | L300–306, L318–325 |
| 4.6 | 阶段 3：值域 $\perp X^{-1}n$、旋转微调、步长 $2\tau$ | 手算 + 程序 | $s=1/3, 1/6$ 两端验证，$\tau \le 5\times 10^{-3}$ 时满足全部 $\kappa=1/12$ 阈值 | `test_part4_and_B_E.py`, `test_example_D_and_5.py` | 通过 | L308–312, L328 |
| 4.7 | Euler 收敛、整体存在、唯一性得对称 | 手算 | 迭代保持在紧集 $\{C_1\le K\le C_2\}$ 内且 $\mathcal{I}$ 关于 $K$ 为二次多项式，故整体存在且收敛 | — | 通过 | L324–332 |
| 4.8 | 方向平均：60° 频率与二十面体 5-设计 | 手算 + 程序 | 60° 误差 $6.66\times 10^{-16}$（90° 两方向误差 $0.25$ 失败）；二十面体误差 $8.88\times 10^{-16}$（三正交轴误差 $0.3592$ 失败） | `test_part4_and_B_E.py` | 通过 | L326, L330 |
| 4.9 | (5.5)–(5.10) | 手算 + 程序 | 独立 $6\times 6$ 验算与 (5.6)–(5.8) 最大差 $1.24\times 10^{-14}$；解析解 $k,\ell,r$ 精确满足 | `test_part4_eq_and_5_3.py` | 通过 | L337–358 |
| 4.10 | 比较定理、$F_c$ 对 $g$ 单调、(5.11)、附录 A、终值 | 手算 + 程序（Sturm + mpmath） | $\partial F_c/\partial g = 6/(5s)>0$；Sturm 定理精确零根认证通过；30 位 RK4 得 $\mu(1/6)=1.40162730890365$，$\Gamma(1/6)/2=1.40162724035375$ | `test_part4_and_B_E.py` | 通过 | L362–373, L403–422 |
| 4.11 | Remark 5.4：公式、特征值范围、$7/5$ | 手算 + 程序 | 三正交轴得 $[1/7,1/7,1/3,1/3,1/3]$ 均值 $7/5$；二轴与不等权破坏 $\sum m_k n_k\otimes n_k=I/3$ | `test_part4_and_B_E.py` | 通过 | L375–377 |
| 5.1 | 参数必然性（$\lambda=5/6$、$1/98$ 等） | 手算 + 程序 | $\lambda<5/6$ 失效，$\lambda=5/6$ 最优得 $119/144$，$\lambda=1,7/6,5/3$ 上界退化至 $0.850,0.868,0.902$ | `test_part3_and_C.py` | 通过 | L200–213 |
| 5.2 | 多余条件、加强结论、推广可行性 | 手算 | 详列各步对一般 $(K_1,\mu_1)<(K_2,\mu_2), f_1$ 的改动点 | — | 通过 | 全文 |
| 5.3 | 更短证明（能否省掉引理 5.2） | 手算 + 程序 | **可完全省掉引理 5.2**：从 $(K_{n'}(s_1), s_1 P_{n'})$ 单步层合 $C_1$ 即可精确匹配 $Z$，且误差更小 | `test_part4_eq_and_5_3.py` | 通过 | L285–294, L328 |
| 5.4 | 极端输入稳定性 | 程序 | $s=1/6,1/3,1/2$ 端点、$W$ 单纯形顶点、$\kappa$ 近退化全部稳定 | `test_part1_2.py`, `test_part3_and_C.py`, `test_part4_and_B_E.py` | 通过 | 全文 |
| 6.1–6.5 | 依赖图、极限、常数、小项和、引用核查 | 手算 | 无循环依赖、极限次序合法、无隐藏后置常数依赖、小项和可控 | — | 通过 | 全文 |
| 6.6 | 三个改动 (a)(b)(c) | 手算 + 程序 | (a) $\kappa=-0.1,\chi=0$ 反例；(b) $S_A-S_B=e_1\otimes e_1, n=e_2$ 反例；(c) $W=\operatorname{diag}(-1,1,1)$ 反例 | `test_part1_2.py`, `test_part4_and_B_E.py`, `test_part3_and_C.py` | 通过 | L116, L264, L198 |
| 6.7 | 摘要与引言核查 | 手算 + 程序 | 未夸大，公开问题写明；HS 剪切界 $123/88, 87/61$ 核对无误 | 命令行验算 | 通过 | L30–69 |
| 例 A | $32^3$ 无对称周期随机场 | 程序 | FFT-CG 求得 $I:C_*I=12.842342 > \text{RHS}=12.799558$；去混叠 $\langle J\rangle=4.24\times 10^{-22}$ | `test_example_A.py` | 通过 | 第 2–4 节 |
| 例 B | 单次/两次层合 | 手算 + 程序 | 精确核对引理 2.1、5.1 与 (5.2) 二阶误差系数 $0.3461$ | `test_part1_2.py`, `test_part4_and_B_E.py` | 通过 | 第 2、5 节 |
| 例 C | 引理 3.1 与引理 4.2 最坏情形优化 | 程序 | 引理 3.1 2D 网格搜索最大比 $0.5960 < 2$；引理 4.2 顶点可精确取等 $\text{gap}=0$ | `test_part1_2.py`, `test_part3_and_C.py` | 通过 | 第 3、4 节 |
| 例 D | 直接找定理反例 | 程序 | 扰动 Stage 3、纯软 Stage 2、200 组 12 方向顺序层合均 $\le 1.4016278 < 3557/2536$ | `test_example_D_and_5.py` | 通过 | Theorem 1.1 |
| 例 E | 按 5.2 节造真实合法有限层合 | 程序 | Stage 3 取 $8,16,32,64$ 轮：$K_*=24/17$（误差 $\le 1.1\times 10^{-15}$），$\bar\mu\to 1.401627$，特征值展宽减半 | `test_part4_and_B_E.py` | 通过 | 第 5.2 节 |
| 例 F | 每一处“足够小”显式不等式 | 手算 + 程序 | 给出引理 5.2（$\le \kappa/(2\sqrt3)$）、Stage 3（$\tau\le 5\times 10^{-3}$）与引理 3.2 的显式可同时满足不等式组 | `test_example_D_and_5.py` | 通过 | 第 3、5 节 |

---

## 2. 每一项的关键重推步骤与具体算例

### 第 1 部分：设定和体积模量

- **1.1（$\mathcal{G}$ 定义与紧性）**：任意可测 $\chi_2$（$\langle\chi_2\rangle=1/2$）对应的有效张量 $C_*(\chi_2)$ 满足 Voigt–Reuss 界 $C_1 \le C_*(\chi_2) \le C_2$。在有限维空间 $\operatorname{Sym}(\operatorname{Sym}(3)) \cong \mathbb{R}^{21}$ 中，其闭包 $\mathcal{G}$ 有界且闭故紧致。由于各向同性且 $K_*=24/17$ 的张量构成闭直线，它与 $\mathcal{G}$ 的交集紧致且非空（如 HS 涂层球给出 $(24/17, 123/88)\in\mathcal{G}$），故最大值 $M$ 必取到。改动条件：若只允许各向同性逼近结构，上界论证无需该限制（见 1.4、3.6），但下界有限步层合并非精确各向同性而是在极限中各向同性；若体积分数仅趋于 $1/2$，需额外用到有效张量集关于体积分数的连续性（见 4.1）。**判定：通过。**
- **1.2（式 (2.2)）**：由 $\Delta\phi=\chi_2-\frac12$ 且 $\langle\phi\rangle=0$，有 $\operatorname{tr}R=\Delta\phi=\chi_2-\frac12$、$\langle R\rangle=0$。于是 $\operatorname{tr}W=\frac12-\operatorname{tr}R=1-\chi_2=\chi_1$，$\langle W\rangle=\frac16 I$。单次层合（法向 $e_1$，$f_1=f_2=1/2$）：$\phi''=\chi_2-\frac12$，$R=(\chi_2-\frac12)e_1\otimes e_1$，故软相 $W=\operatorname{diag}(2/3,1/6,1/6)$（迹 1）、硬相 $W=\operatorname{diag}(-1/3,1/6,1/6)$（迹 0），平均 $\frac16 I$。$32^3$ 网格实测误差 $5.55\times 10^{-16}$ 与 $2.78\times 10^{-17}$。**判定：通过。**
- **1.3（引理 2.1）**：独立设 $e_0 = I + \beta R$ 使 $F(e)=\langle e:C_1 e\rangle + 6\alpha\langle\chi_2 \operatorname{tr}e\rangle$ 极小。Euler–Lagrange 方程 $\operatorname{div}(C_1 e_0 + 3\alpha\chi_2 I)=0$ 给出 $(K_1+\frac43\mu_1)\beta + 3\alpha = \frac73\beta + 3\alpha = 0 \Rightarrow \beta = -\frac97\alpha$。利用 $\langle\chi_2\Delta\phi\rangle = \langle(\chi_2-\frac12)^2\rangle = \frac14$，得 $F(e_0)-\frac92\alpha^2 = 9 + 9\alpha - \frac{27}{28}\alpha^2 - \frac92\alpha^2 = 9 + 9\alpha - \frac{153}{28}\alpha^2$。对 $\alpha$ 求极大得 $\alpha^* = \frac{9}{2\cdot 153/28} = \frac{14}{17}$，代回得 $\beta^* = -\frac{18}{17}$、二次项系数 $-\frac{27}{28}\alpha^* = -\frac{27}{34}$、极大值 $\frac{216}{17}$。又 $C_1,\delta C$ 最小特征值均为 $2\mu_1=2$，由 Cauchy–Schwarz $2\|e-e_0\|^2 + 2\|\chi_2(e-\alpha I)\|^2 \ge \|\chi_2(e_0-\alpha I)\|^2 = (\frac{18}{17})^2\|\chi_2 W\|^2$。单次层合精确计算：$\text{LHS}=I:C_*I = 90/7 \approx 12.857143$，$\|\chi_2 W\|^2 = 1/12$，$\text{RHS}=216/17+(18/17)^2/12 \approx 12.799308$，余量 $+0.05783$；两次层合（$\rho_1=1/4,\rho_2=1/3$）：$\text{LHS}=12.75 > \text{RHS}=12.740917$；$32^3$ 随机场：$\text{LHS}=12.842342 > \text{RHS}=12.799558$。**判定：通过。**
- **1.4（引理 2.1 推论）**：若 $C_*(\chi_2^{(n)}) \to C_*$（各向同性，$K_*=24/17$），则 $I:C_*^{(n)}I \to I:C_*I = 9\cdot\frac{24}{17} = \frac{216}{17}$，由引理 2.1 立即得 $\|\chi_2^{(n)}W^{(n)}\|^2 \le (\frac{17}{18})^2(I:C_*^{(n)}I - \frac{216}{17}) \to 0$。全程无需假设 $C_*(\chi_2^{(n)})$ 各向同性。**判定：通过。**

### 第 2 部分：$W$ 的符号

- **2.1（引理 3.1 第 1 步）**：对有界非负可测 $a$，$(1+aT)F=f$ 与 $TF$ 作内积得 $\langle F, TF\rangle + \langle a(TF)^2\rangle = \langle f, TF\rangle$。由 $0\le T^2\le T\le 1$ 得 $\|TF\|^2 \le \langle F,TF\rangle \le \|f\|\|TF\| \Rightarrow \|TF\|\le\|f\|$，进而 $\|F\| \le \|f\| + (\sup a)\|TF\| \le (1+\sup a)\|f\|$。对 $A_\theta = 1+\theta aT$（$\theta\in[0,1]$），$\|A_\theta^{-1}\| \le 1+\sup a$ 一致有界，故沿 $\theta$ 有限步幂级数延拓即得 $A_1$ 可逆；其伴随 $1+Ta$ 可逆且 $(1+Ta)^{-1}T = T(1+aT)^{-1}$ 范数 $\le 1$。2D 网格 $a=10^6$ 实测 $\|(1+Ta)^{-1}T\|_2 = 0.9756 \le 1$。**隐含条件**：需补写 $a$ 可测（若 $a$ 不可测或无界，乘子算子 $aT$ 在 $L^2$ 上无定义或无界，延拓失效）。**判定：有缺口（可补）。**
- **2.2（引理 3.1 第 2 步）**：对光滑 $a,f\ge 0$，令 $u=\Delta^{-1}(F-\langle F\rangle)\in H^2(\mathbb{T})$，则 $\langle F\rangle + \Delta u + a\partial_{ee}u = f$。算子主象征 $|\xi|^2 + a(x)(\xi\cdot e)^2 \in [|\xi|^2, (1+\sup a)|\xi|^2]$ 一致椭圆（即使 $a$ 在大集合上为 0 亦然），故 $u\in C^\infty(\mathbb{T})$。在 $u$ 的极大值点 $x_0$ 处 $\Delta u(x_0)\le 0, \partial_{ee}u(x_0)\le 0$，得 $\langle F\rangle \ge f(x_0) \ge 0$（注意得到的是均值 $\langle F\rangle$ 而非 $F(x_0)$）。由 $\langle mf\rangle = \langle 1\cdot(1+aT)^{-1}f\rangle = \langle F\rangle \ge 0$ 对一切光滑 $f\ge 0$ 成立，得 $m\ge 0$。一般有界 $a\ge 0$ 由磨光逼近 $a_k\to a$ a.e. 与控制收敛得 $F_k-F=(1+a_kT)^{-1}((a-a_k)TF)\to 0$。注：数值上若在粗网格用不连续 $a$ 做谱截断（无磨光），Gibbs 振荡会破坏离散最大值原理（实测 $8\times 8$ 随机不连续 $a$ 出现 $\min m = -0.1417$），而光滑 $a$ 在 $N=8,12,16$ 上稳定 $\min m = 0.6082 > 0$，验证了连续 PDE 需经光滑逼近的必要性。**判定：通过。**
- **2.3（引理 3.1 第 3 步）**：由 $a=\chi/t, z=v+t, g=\chi v$ 得 $(1+Ta)z = \kappa+t+T(ag)$，故 $z=(\kappa+t)m+r$，其中 $\|r\| \le \|ag\| = \|g\|/t$。因 $\kappa\ge 0, t>0, m\ge 0$，故 $v \ge -t+r \Rightarrow v_- \le t+|r|$，从而 $\|v_-\| \le t+\|g\|/t$。$g\ne 0$ 取 $t=\|g\|^{1/2}$ 得 $2\|g\|^{1/2}$；$g=0$ 令 $t\to 0$ 得 $\|v_-\|=0$。极端情形实测：$\chi=0$ 得 $0\le 0$，$\chi=1$ 得 $0\le 0.8165$，$\kappa=0$ 得 $0.2011\le 0.8906$，均成立；若 $\kappa=-0.1<0$ 且 $\chi=0$ 则 $0.1 \not\le 0$ 失效（见 6.6(a)）。**判定：通过。**
- **2.4（用于 $v=e\cdot We$）**：因 $T(1/2)=0$，故 $e\cdot Re = T(\chi_2-1/2) = T\chi_2$，$e\cdot We = \frac16 - T\chi_2$，满足引理 3.1（$\kappa=1/6$）。在 $32^3$ 网格上沿晶格轴 $e_1$、对角 $(1,1,1)/\sqrt3$ 及无理方向 $[1,\sqrt2,\pi]$ 验证，比值 $\|v_-\|/(2\|\chi_2 v\|^{1/2})$ 分别为 $0.1036, 0.1205, 0.1072$。**判定：通过。**
- **2.5（引理 3.2）**：取单位球面 $\delta$ 网 $N_\delta$，设 $u$ 为 $W$ 最小特征值对应单位特征向量，取 $e\in N_\delta$ 使 $|e-u|\le\delta$，则 $|e\cdot We - u\cdot Wu| \le 2\delta\|W\|_{\text{op}} \le 2\delta|W|$，故 $w_- \le \sum_{e\in N_\delta}(e\cdot We)_- + 2\delta|W|$。先固定 $\delta$ 令 $n\to\infty$ 得 $\limsup_n\|w_-^{(n)}\| \le 2\delta/\sqrt3$，再令 $\delta\to 0$ 得 $\|w_-^{(n)}\|\to 0$（极限次序合法）。在软相 $\operatorname{tr}W=1$，至多两负特征值，故 $1\le\operatorname{tr}W^+\le 1+2w_-\le 1+3w_-$，且 $|W-\widehat W| \le |W^-| + (\operatorname{tr}W^+-1)\frac{|W^+|}{\operatorname{tr}W^+} \le (\sqrt2+2)w_- \le 6w_-$；数值优化表明精确尖锐常数为 $\sqrt6 \approx 2.44949$（在 $(-t,-t,1+2t)$ 取到）。Calderón–Zygmund 给出 $\|W^{(n)}\|_{L^q} \le C_q$ 一致有界，由 Hölder 插值立即得 $L^p$（$p<\infty$）收敛。**判定：通过。**

### 第 3 部分：上界

- **3.1（(4.1)–(4.3)）**：由四次齐次多项式调和分解 $\mathcal{L}(R)(X)=\frac67|X|^2(X\cdot RX)-\frac3{35}(\operatorname{tr}R)|X|^4$，直接求迹得 $\operatorname{tr}\mathcal{L}(R)=R$、双迹 $\operatorname{tr}\operatorname{tr}\mathcal{L}(R)=\operatorname{tr}R$，且 $h=T_4-\mathcal{L}(R)$ 无迹故与 $\mathcal{L}(R)$ 逐点正交，$|\mathcal{L}(R)|^2=\frac67|R|^2-\frac3{35}(\operatorname{tr}R)^2$。单 Fourier 模 $R=n\otimes n$ 实测：$|\mathcal{L}(R)|^2=27/35$，$|h|^2=8/35$，$\mathcal{L}(R):h=-2.08\times 10^{-17}$，由 Plancherel 得 $N=\langle|h|^2\rangle=\frac14\cdot\frac8{35}=\frac2{35}$。**判定：通过。**
- **3.2（(4.4)）**：在 Fourier 空间，$\widehat{\nabla\nabla(E^\alpha:\nabla\nabla\Delta^{-1}\phi)}_{ij}(\xi) = \frac{\xi_i\xi_j(E^\alpha:\xi\otimes\xi)}{|\xi|^4}\widehat{\chi_2}(\xi) = \widehat{(T_4:E^\alpha)}_{ij}(\xi)$，故 $T_4:E^\alpha$ 是周期函数 Hessian。因 $\chi_2\in L^\infty$，Calderón–Zygmund 保证 $R, T_4 \in L^3(\mathbb{T})$；对光滑逼近 $\chi_{2,\epsilon}\to\chi_2$ 于 $L^3$，三次零拉格朗日 $\langle\operatorname{cof}(T_4:E^\alpha):R\rangle=0$ 与 $\langle\det W\rangle=\det\langle W\rangle=1/216$ 在 $L^3$ 极限下保持。去混叠 $32^3$ 网格实测 $\langle J\rangle=4.235\times 10^{-22}$、$\langle\det W\rangle-1/216=0.000$。**判定：通过。**
- **3.3（(4.6) 与引理 4.1）**：利用 $\sum_{\alpha=1}^5 E^\alpha_{kl}E^\alpha_{mn} = \frac12(\delta_{km}\delta_{ln}+\delta_{kn}\delta_{lm})-\frac13\delta_{kl}\delta_{mn}$ 与 $\operatorname{cof}G:R$ 恒等式即得 (4.6)。`test_part3_and_C.py` 在 3 组非对角随机有理数 $W$（$\operatorname{tr}W=1$）与随机有理 $h$ 上做精确有理算术检验，(4.6) 与引理 4.1 软/硬相公式之差严格为 `0`，与定义之差 $\le 1.67\times 10^{-16}$。**判定：通过。**
- **3.4（(4.7) 与引理 4.2）**：展开 $\frac56|h|^2-2J$ 后 $|h|^2$ 项精确抵消，配平方得 $\frac{163}{1890}-\frac4{35}|W|^2-\frac75\det W + 2\sum_l w_l|h^l+\frac1{14}B^l|^2$（其中 $-\frac1{98}\sum_l w_l|B^l|^2 = -\frac1{98}(-\frac4{15}+\frac23|W|^2+\frac65\det W)$）。极端点实测：$W=\operatorname{diag}(1,0,0), \operatorname{diag}(1/2,1/2,0), I/3$ 时 $\min_h(\text{LHS}-\text{RHS})=0$（均精确可取等）；内点 $W=\operatorname{diag}(0.6,0.3,0.1)$ 时 $\min_h(\text{LHS}-\text{RHS})=3.9176\times 10^{-4}>0$（因 $h^l=-\frac1{14}B^l$ 对 3 个相异特征值超定）。去掉 $W\ge 0$ 时取 $W=\operatorname{diag}(-1,1,1)$ 与 $h=10\,\text{bas}_0$ 得 $\text{LHS}-\text{RHS}=-3.9129<0$，引理失效。**判定：通过。**
- **3.5（命题 4.3）**：$J(R,h)$ 是三次多项式，由引理 3.2 的 $L^p$ 收敛与一致 $L^p$ 界，将 $W$ 替换为 $\widehat W$ 使所有空间平均误差为 $o(1)$。精确有理核对：$\langle|\widehat W|^2\rangle_1 = \frac23+o(1)$，$\langle\det\widehat W\rangle_1=\frac1{108}+o(1)$，$\frac{163}{1890}-\frac4{35}\cdot\frac23-\frac75\cdot\frac1{108} = -\frac{11}{3780}$；由 $\frac56 H_1 - \frac1{270}-\frac16(2N-H_1) \ge -\frac{11}{3780}+o(1)$ 得 $H_1 \ge \frac{N}{3}+\frac1{270}-\frac{11}{3780}+o(1)=\frac5{252}+o(1)$，故 $\eta = 1-\frac{35}4 H_1 \le \frac{119}{144}+o(1)$。这里先对每个 $n$ 做空间平均再对实数列 $\eta^{(n)}$ 取 $\limsup_n$，无极限交换问题。**判定：通过。**
- **3.6（4.3 节试探场）**：$\operatorname{sym}(RE^\alpha)=e(E^\alpha\nabla\phi)$ 且 $T_4:E^\alpha=e(\nabla\psi^\alpha)$ 均属 $H^1(\mathbb{T};\mathbb{R}^3)$ 对称梯度，故相容。对每个 $n$，先对 $\alpha=1,\dots,5$ 求平均 $\frac15\sum_\alpha E^\alpha:C_*(\chi_2^{(n)})E^\alpha \le \frac15\sum_\alpha \langle e^\alpha:C^{(n)}e^\alpha\rangle$，再取 $\liminf_n$；因极限 $C_*$ 各向同性，左侧趋于 $2\mu$，不要求逼近张量各向同性。非最优参数检验：$a=b=0$ 给 Voigt 界 $\mu\le 3/2$；$b=0$ 最优 $a=-15/14$ 给 $\mu\le 79/56\approx 1.41071$。**判定：通过。**
- **3.7（(4.12) 与单调性）**：对二次型 (4.11) 关于 $a,b$ 求极小得 $a^*=-\frac{5(24\eta+49)}{14(8\eta+11)}, b^*=\frac{10}{8\eta+11}$，代入除以 2 得 $\mu(\eta)=\frac{861+632\eta}{56(11+8\eta)}$。导数 $\mu'(\eta)=\frac{8}{7(8\eta+11)^2}>0$ 严格递增。三值精确复核：$\mu(0)=123/88\approx 1.39773$，$\mu(119/144)=3557/2536\approx 1.4026025$，$\mu(1)=1493/1064\approx 1.4031955$。**判定：通过。**

### 第 4 部分：下界

- **4.1（$\mathcal{P}$ 定义）**：由生成元 $(C_2,0)$ 与 $(C_1,S)$（$S\ge 0, \operatorname{tr}S=1$）及凸组合保持 $S\ge 0$、$\operatorname{tr}S$ 为软相体积分数，且层合保持 $C_1\le C\le C_2$。缺口：当 $(C,S)\in\mathcal{P}$ 为极限点且 $\operatorname{tr}S=1/2$ 时，逼近序列的 $\operatorname{tr}S^{(k)}$ 可能仅趋于 $1/2$，文中直接援引有效张量集关于体积分数的连续性但未证/未引。但在 Stage 3 中，有限步离散在 $s=1/6$ 处精确满足 $\operatorname{tr}S=1/2$，故不影响主定理。**判定：有缺口（可补）。**
- **4.2（引理 5.1）**：在两层中分别取常应变 $I+\frac97 S_A$ 与 $I+\frac97 S_B$，当且仅当 $S_A-S_B=\tau n\otimes n$ 时应变跳 $\frac97\tau n\otimes n$ 几何相容，对应应力跳 $-\frac{18}7\tau(I-n\otimes n)$ 满足牵引连续 $(I-n\otimes n)n=0$，平均即得 (5.1)。$S=\frac16 I$ 时 $\frac{17}{14}CI=\frac{36}7 I \Rightarrow K=\frac{24}{17}$。`test_part4_and_B_E.py` 对正/负倍数单次层合及两次层合实测残差 $\le 1.26\times 10^{-15}$；若 $S_A-S_B=e_1\otimes e_1$ 而法向取 $e_2$，残差 $0.7989$ 立刻失败。**判定：通过。**
- **4.3（式 (5.2) 薄层公式）**：将精确层合公式 $C_*(\rho) = C + \rho D - \rho(1-\rho) D N (N^T((1-\rho)A+\rho C)N)^{-1} N^T D$ 在 $\rho=0$ 处泰勒展开即得 $C+\rho\mathcal{I}(A,C,n)+O(\rho^2)$。因 $C_1\le A,C\le C_2$，声学张量满足 $N^T((1-\rho)A+\rho C)N \ge N^T C_1 N \ge I_3$ 一致正定，故余项 $O(\rho^2)$ 与 $\mathcal{I}$ 的 Lipschitz 常数一致有界。实测 $\rho=10^{-1}\dots 10^{-4}$ 时 $\text{err}/\rho^2 \to 0.3461$。**判定：通过。**
- **4.4（引理 5.2）**：记 $Z'-Z=P-N$（$P,N\ge 0, PN=0$），特征向量均在 $V$ 内。先加 $P$ 再减 $N$，所有中间态均 $\ge \kappa$ 于 $V$。若 $|Z'-Z| \le \frac{\kappa}{2\sqrt3}$，则：中间态迹 $\le (1-\kappa)+\sqrt3|Z'-Z| \le 1-\frac\kappa2 < 1$，且减项每步体积分数 $\rho = 2p/\kappa \le 2|Z'-Z|/\kappa \le 1/\sqrt3 < 1$，总插入体积分数 $\le \frac{4\sqrt3}{\kappa}|Z'-Z|$，故 $c_\kappa = \frac{12\sqrt3}{\kappa}$ 只依赖 $\kappa$。在 2D 平面（$\kappa=1/12$）、1D 子空间（$\kappa=0.05$）与迹近 1（$\operatorname{tr}Z=0.94$）下构造性验证全部通过（残差 $\le 2.18\times 10^{-15}$）。**缺口**：原文未明写减项需 $\rho=2p/\kappa\le 1$，补明 $|Z'-Z|\le\frac{\kappa}{2\sqrt3}$ 即可。**判定：有缺口（可补）。**
- **4.5（阶段 1、2）**：对 $(B,X)\in\mathcal{P}$ 与 $n\in\operatorname{range}(X)$，取 $a=(n\cdot X^{-1}n)^{-1}$ 使 $Z=X-an\otimes n \ge 0$ 秩降 1 且值域正交于 $X^{-1}n$。在 Stage 2，$X$ 为 $xy$ 平面上秩 2 阵，故 $Z=s'p'\otimes p'$ 为秩 1 阵（$p'=p_j+O(\tau), s'=s+O(\tau)$），插入合法单层 $L_{p'}(s')$，每轮移除 $\tau\sum_{j=1}^3 m_j\otimes m_j = \frac32\tau P_z$。$s=1/2$ 与 $s=1/6$ 两端及例 E 验证精确。**判定：通过。**
- **4.6（阶段 3）**：对 $X=sI+O(\tau)$（$s\in[1/6,1/3]$），$Z=X-an_j\otimes n_j$ 秩 2，值域 $V=(X^{-1}n_j)^\perp = (n')^\perp$，在 $V$ 上等于 $s+O(\tau)$。由引理 5.2（$\kappa=1/12$）微调 $(K_{n'}(s), sP_{n'})$ 至 $(A,Z)\in\mathcal{P}$，满足 $|A-K_{n_j}(s)|=O(\tau)$。每轮移除 $\tau\sum_{j=1}^6 n_j\otimes n_j = 2\tau I$。例 F 实测在 $s=1/6$ 端当 $\tau\le 5\times 10^{-3}$ 时所有条件同时满足。**判定：通过。**
- **4.7（Euler 收敛、存在性与对称性）**：虽然每轮离散张量不对称，但所有有限步迭代均落在紧集 $\{C_1\le K\le C_2\}$ 内；且 $\mathcal{I}(A,K,n)$ 关于 $K$ 是二次多项式（声学张量 $Q_A(n)$ 不含 $K$），故右端在紧集邻域内光滑 Lipschitz。由 Euler 法在最大存在区间上一致收敛于解，解必留在紧集 $\{C_1\le K\le C_2\}$ 内，从而不会爆破，整体存在于 $[1/6,1/2]$ 与 $[1/6,1/3]$。限制在对称子空间上的解由唯一性与全方程解重合。**判定：通过。**
- **4.8（方向平均与球面设计）**：Stage 2 中绕 $e_z$ 旋转四阶张量仅含频率 $0,\pm 2,\pm 4$，互成 $60^\circ$ 的三方向精确消去频率 $2,4$（实测误差 $6.66\times 10^{-16}$）；若换为 $90^\circ$ 两方向，频率 4 不消去（误差 $0.25$），退化为四方对称。Stage 3 中 $\mathcal{I}(K_n(s),C,n)$ 是 $n$ 的至多 4 次偶多项式，正二十面体 12 顶点为球面 5-设计（实测 $\max|\sum(n_j\cdot x)^4 - 6/5| = 8.88\times 10^{-16}$）；若换为三正交轴，误差 $0.3592$，退化为立方对称而非各向同性。**判定：通过。**
- **4.9（(5.5)–(5.10)）**：由引理 5.1 在 $(P_z/\sqrt2, e_z\otimes e_z)$ 基底上直接展开即得 (5.5)，代入 $k(s)=\frac{16(7-3s)}{3(7+8s)}$ 得 $r(s)=\frac{2(49+6s-54s^2)}{3(7+8s)}>0$（$s=1/6,1/3,1/2$ 处分别为 $97/25, 90/29, 7/3$）。`test_part4_eq_and_5_3.py` 独立从 3 方向 $6\times 6$ 张量求和计算 Stage 2 右端，与 (5.6)–(5.8) 最大差 $1.24\times 10^{-14}$。**判定：通过。**
- **4.10（比较定理、Sturm 独立认证与终值）**：直接求偏导得 $\frac{\partial F_c}{\partial g} = \frac{6}{5s} > 0$，故 $g\ge G$ 推出 $\frac{dc}{dt} \ge F_c(\frac13-t, G(\frac16+t), c)$，再由 $G(0)=\Gamma(0)=2$ 与严格不等式 (5.11) 得 $c(\frac13-t)\ge\Gamma(t)$（比较方向正确）。`test_part4_and_B_E.py` **不依赖 Bernstein 系数**，改用 **Sturm 定理精确有理实根计数**：$F_g-G'$ 分子 23 次、分母 3 次，在 $[0,1/3]$ 上均严格 0 个实根且中点为正；$F_c-\Gamma'$ 分子 19 次、分母 4 次，在 $[0,1/6]$ 上均严格 0 个实根且中点为正。30 位精度 `mpmath` RK4 独立积分（500 步与 1000 步差 $6.23\times 10^{-14}$）得 $\frac12 c(1/6) = 1.401627308903648$，认证下界 $\frac12\Gamma(1/6) = 1.401627240353748 > 1.4016272$。**判定：通过。**
- **4.11（Remark 5.4）**：在 6 维 $\operatorname{Sym}(3)$ 上 $\operatorname{tr}\Gamma(n) = 2-\frac47=\frac{10}7$，减去各向同性方向 $I/\sqrt3$ 的贡献 $\frac13(1-\frac47)=\frac17$，得 5 维无迹空间迹 $\frac97$。当 $\sum m_k n_k\otimes n_k = \frac13 I$ 时，由 Cauchy–Schwarz 得特征值 $\gamma_i\in[\frac17,\frac13]$，凸函数均值在 $(\frac17,\frac17,\frac13,\frac13,\frac13)$（即三正交等权轴）取最大 $7/5=1.400000$。若换为二正交轴或不等权 $(0.5,0.3,0.2)$，特征值越出 $[\frac17,\frac13]$，剪切均值虽达 $1.402353$ 与 $1.400694$，但已不再满足最小体积模量条件。**判定：通过。**

---

## 3. 第 5 部分：扰动、参数必然性与更短证明

- **5.1（参数必然性）**：在 $\lambda|h|^2 - 2J$ 中，关于 $h$ 的二次部分为 $\sum_{l=1}^3(\lambda - \frac56 + 2w_l)|h^l|^2$。为对所有 $W\ge 0$（含 $w_l=0$）保持下有界，**必须** $\lambda \ge \frac56$。而当 $\lambda > \frac56$ 时，`test_part3_and_C.py` 在单纯形网格上用线性规划求最优仿射下界 $c_0 + c_1|W|^2 + c_2\det W$，结果显示：$\lambda = 5/6$ 给 $\eta \le 119/144 \approx 0.82639$，$\lambda = 1$ 退化至 $0.84997$，$\lambda = 7/6$ 退化至 $0.86782$，$\lambda = 5/3$ 退化至 $0.90242$。因此 $\lambda = 5/6$ 是**唯一最优乘子**，$1/98 = \frac{2}{14^2}$ 则是精确配方常数，并非随意挑选。
- **5.2（多余条件与推广性）**：
  - **可加强/多余之处**：引理 3.2 中的常数 $6w_-$ 可加强至尖锐常数 $\sqrt6 w_-$；5.1 节的体积分数连续性断言在主定理证明中可省去；引理 5.2 可完全省去（见 5.3）。
  - **推广到一般 $(K_1,\mu_1) < (K_2,\mu_2)$ 与体积分数 $f_1\in(0,1)$**：上界中引理 2.1 的最优 $\alpha,\beta$ 与 $W=\frac{f_1}{3}I-R$（$\operatorname{tr}W=f_1\chi_1$？注意一般体积分数应取 $W=\frac{f_2}{3}I-R$ 使硬相 $W=0$ 且软相 $\operatorname{tr}W=1$），引理 3.1–3.2 与引理 4.2（只依赖 $W\ge 0, \operatorname{tr}W=1$）可直接推广，但 4.1 节的 $R=\frac{f_2}{3}I-W$ 会改变引理 4.1 的系数，从而引理 4.2 的配方系数与最优乘子 $\lambda$ 需重新计算（不一定仍是 $5/6$）；下界中只要 $K_1<K_2, \mu_1<\mu_2$，线性关系 (5.1) 可按一般 Hashin–Shtrikman 极化场重写，ODE 系数相应变化。
- **5.3（更短证明：完全省去引理 5.2）**：
  - 原文在 Stage 3 中引入引理 5.2（包含 Adding、Removing、辅助态 $B'$ 及 $P-N$ 谱分解）仅为了把 $(K_{n'}(s), sP_{n'})$ 微调至状态 $Z = X - a n_j\otimes n_j$（在平面 $V=(n')^\perp$ 上具有两个略微不等的特征值 $0 < s_1 \le s_2 < \frac12$）。
  - **更短替代构造**：设 $Z = s_1 u_1\otimes u_1 + s_2 u_2\otimes u_2$（$s_1 \le s_2$，$u_1,u_2\in V$ 正交单位向量）。直接从 $(K_{n'}(s_1), s_1 P_{n'})\in\mathcal{P}$ 出发，只需**一次**与纯软相 $(C_1, s_1 P_{n'} + (1-2s_1) u_2\otimes u_2)\in\mathcal{P}$ 沿法向 $u_2$、体积分数 $\rho = \frac{s_2-s_1}{1-2s_1} = O(\tau)$ 的层合，即精确得到状态 $Z$，且 $|A - K_{n_j}(s)| = O(|s_1-s| + |s_2-s_1| + |n'-n_j|) = O(\tau)$！
  - **效果**：完全省去引理 5.2（删去整段 Removing 与 $B'$ 构造）。`test_part4_eq_and_5_3.py` 实测该构造在 $N_3=4,8,16,32$ 时均严格合法（状态规则残差 $\le 1.43\times 10^{-14}$，$K_*=24/17$ 精确到 $6.66\times 10^{-16}$），且各向同性展宽比原文小约 4 倍（$N_3=32$ 时 $\bar\mu=1.40161653$，展宽仅 $6.41\times 10^{-4}$）。
- **5.4（极端输入稳定性）**：在端点 $s\in\{1/6, 1/3, 1/2\}$、单纯形顶点 $W\in\{\operatorname{diag}(1,0,0), \operatorname{diag}(1/2,1/2,0), I/3\}$、$\kappa=0.05$ 近退化及 $a=10^6$ 极大系数下，全部不等式与数值行为均稳定无奇点。

---

## 4. 第 6 部分：整体逻辑、极限、常数与条件改动

- **6.1（依赖图）**：
  - 上界链：设定 (2.1)–(2.2) $\to$ 引理 2.1 $\to$ 推论 ($\|\chi_2 W\|\to 0$) $\to$ 引理 3.1 $\to$ 引理 3.2 ($W-\widehat W\to 0$ 于 $L^p$)；同时 (4.1)–(4.4) $\to$ 引理 4.1 $\to$ 引理 4.2；合流 $\to$ 命题 4.3 ($\limsup\eta\le 119/144$) + 4.3 节试探场 (4.9)–(4.12) $\to$ Theorem 1.1 上界。
  - 下界链：$\mathcal{P}$ 定义 $\to$ 引理 5.1 + (5.2) + 引理 5.2 $\to$ 命题 5.3 (Stage 1$\to$2$\to$3) $\to$ 标量 ODE (5.5)–(5.10) + 附录 A 认证 (5.11) $\to$ Theorem 1.1 下界。
  - **无循环依赖**；所有被调用引理的假设均在调用处满足（除 2.1、4.1、4.4 的三处轻微未明写条件）。
- **6.2（每一处取极限）**：
  1. 引理 3.1 第 2 步：$k\to\infty$（固定 $a,f$，磨光 $a_k\to a$，$L^2$ 控制收敛）。
  2. 引理 3.1 第 3 步：$g=0$ 时 $t\to 0^+$（固定 $\chi,\kappa$，无其他参数）。
  3. 引理 3.2：先固定 $\delta>0$ 对有限网 $N_\delta$ 取 $n\to\infty$，再令 $\delta\to 0$（无无穷项求和）。
  4. 式 (4.4)：固定 $\chi_2$，光滑逼近 $\epsilon\to 0$ 于 $L^3$。
  5. 命题 4.3 与 4.3 节：对标量序列 $\eta^{(n)}$ 与平均能量取 $n\to\infty$（$\limsup/\liminf$）。
  6. 命题 5.3：Stage 2 与 Stage 3 中取 Euler 步长 $\tau\to 0$（固定区间 $[1/6,1/2]$ 与 $[1/6,1/3]$）。
- **6.3（常数依赖核查）**：引理 3.1 常数 $2$ 为普适常数；引理 3.2 常数 $6$ 普适、$C_q$ 仅依赖 $q$；(5.2) 误差常数仅依赖 $C_1,C_2$；引理 5.2 的 $c_\kappa$ 仅依赖 $\kappa$（在 Stage 3 中固定取 $\kappa=1/12$，不依赖 $\tau$）。未发现常数偷偷依赖后置参数的错误。
- **6.4（小项求和）**：引理 3.2 对有限网 $N_\delta$ 求和（有限项）；Stage 2/3 每轮误差 $O(\tau^2)$，总轮数 $O(1/\tau)$，累积全局误差 $O(\tau)\to 0$（离散 Gronwall 严格可控）。
- **6.5（引用定理与未证标准事实）**：
  - 引用外部定理：周期均匀化与一般 $G$-闭包等价及层合包含于 $\mathcal{G}$ [FM86, Milton02]；Calderón–Zygmund $L^p$ 有界性（标准，因 $\chi_2\in L^\infty$ 满足假设）；光滑一致椭圆方程正则性（标准，满足假设）；Hessian 零拉格朗日 [BCO81]（标准）；球面 5-设计（标准，已独立验算）；一阶标量 ODE 比较定理（标准，已核对 $\partial F_c/\partial g > 0$）。
  - 未证明也未注出处的标准事实：(i) 5.1 节有效张量集关于体积分数的连续性（可补，且主定理可绕开）；(ii) 引理 3.1 第 2 步中 $\langle mf\rangle \ge 0\ (\forall f\in C^\infty_+)\Rightarrow m\ge 0$ a.e.（标准稠密性）。
- **6.6（三个核心条件改动结果）**：
  - **(a) 引理 3.1 允许 $\kappa < 0$**：第 3 步“$(\kappa+t)m\ge 0$”在 $t<-\kappa$ 时失效。**反例**：$\chi\equiv 0, \kappa=-0.1$，则 $v\equiv -0.1$，$\|v_-\|=0.1$，而 $2\|\chi v\|^{1/2}=0$，不等式失败。
  - **(b) $\mathcal{P}$ 第二条规则去掉“$S_A-S_B$ 是 $n\otimes n$ 的倍数”**：引理 5.1 中应变跳 $\frac97(S_A-S_B)$ 不再满足法向 $n$ 的秩一相容条件，线性关系 (5.1) 失效。**反例**：将 $(C_1, e_1\otimes e_1)$ 与 $(C_2, 0)$ 沿 $n=e_2$ 以 $1/2$ 比例层合，(5.1) 残差达 $0.798856$，体积模量也不再保持极小。
  - **(c) 引理 4.2 去掉 $W\ge 0$，只保留 $\operatorname{tr}W=1$**：平方和项 $2\sum_l w_l|h^l+\frac1{14}B^l|^2$ 出现负权重，下界无界。**反例**：$W=\operatorname{diag}(-1,1,1)$，$h=10\,\text{bas}_0$，实测 $\text{LHS}=-2.769539 < \text{RHS}=1.143386$（差 $-3.912925$）。
- **6.7（摘要与引言核查）**：摘要与引言均如实陈述了 $M$ 的精确值仍开放、上下界是否取到未知、且未推广到其他模量/体积分数，无夸大。引言中的 HS 剪切界 $123/88\approx 1.39773$ 与 $87/61\approx 1.42623$ 及间隙 $<0.00098$ 均精确无误。

---

## 5. 必须实际构造的例子（A–F）结果汇总

- **例 A（$32^3$ 无对称周期随机场，`work/test_example_A.py`）**：对各向异性低通滤波高斯随机场按中位数精确截断得 $\langle\chi_2\rangle=0.5$。直接由 FFT 算得 $\max|\operatorname{tr}W-\chi_1|=5.55\times 10^{-16}$、$\max|\langle W\rangle-I/6|=2.78\times 10^{-17}$、$\max|\mathcal{L}(R):h|=2.23\times 10^{-16}$；用 FFT-CG 求解三维线弹性单胞问题得 $I:C_*I = 12.84234184$（$K_{\text{eff}}=1.426927 > 24/17$），$\|\chi_2 W\|^2 = 0.08355650$，引理 2.1 右端 $=12.79955816$，余量 $+0.04278 > 0$。另在 $32^3$ 去混叠带限场上验证 $\langle J\rangle=4.235\times 10^{-22}$、$\langle\det W\rangle-1/216=0.000$。
- **例 B（手算单次/两次层合，`work/test_part1_2.py`, `work/test_part4_and_B_E.py`）**：单次层合精确得 $I:C_*I=90/7$、$\|\chi_2 W\|^2=1/12$、引理 5.1 残差 $0$；两次层合（$\rho_1=1/4,\rho_2=1/3$）精确得 $I:C_*I=12.75$、$\|\chi_2 W\|^2=1/32$；式 (5.2) 二阶误差比 $\text{err}/\rho^2 \to 0.3461$。
- **例 C（引理 3.1 与引理 4.2 最坏情形优化，`work/test_part1_2.py`, `work/test_part3_and_C.py`）**：
  - 引理 3.1：在 $10\times 10$ 周期网格上用随机局部搜索优化 $(\chi,\kappa)$，最大比值 $\|v_-\|/\|\chi v\|^{1/2} = 0.595972$（界为 $2.0$，在 $\kappa=0.0515, f=0.3$ 处取得）。
  - 引理 4.2：用 BFGS 对 $h\in\mathbb{R}^9$ 优化，在顶点 $W=\operatorname{diag}(1,0,0), \operatorname{diag}(1/2,1/2,0), I/3$ 处 $\min_h(\text{LHS}-\text{RHS})=0$（紧致取等），内点 $W=\operatorname{diag}(0.6,0.3,0.1)$ 处严格正 $3.9176\times 10^{-4}$。
- **例 D（直接寻找定理反例，`work/test_example_D_and_5.py`）**：
  - 在 Stage 3 中插入一般合法横观各向同性材料 $(A_z(s), \operatorname{diag}(s,s,z))$（$z=\alpha s, \alpha\in[0,0.95]$），$\mu(1/6)$ 随 $\alpha$ 增大单调下降（$\alpha=0.05\to 1.401587$, $\alpha=0.5\to 1.401103$, $\alpha=0.95\to 1.400435$）；5 段分段常数 $\alpha(s)$ Nelder–Mead 优化收敛回 $\alpha\equiv 0$（加密复核 $\mu=1.40162782$）。
  - 纯软相 Stage 2 接 Stage 3 得 $\mu(1/6)=1.39874120$；200 组 12 方向顺序层合最大均值为 $1.39962264 \le 7/5$。**未发现任何反例。**
- **例 E（按 5.2 节构造真实合法有限层合，`work/test_part4_and_B_E.py`）**：每一步均使用精确有限厚度层合公式及引理 5.2 微调，确保全部中间态严格满足引理 5.1（最大残差 $\le 1.13\times 10^{-14}$）：
  - Stage 3 8 轮：$K_*=1.411764705882$（误差 $4.44\times 10^{-16}$），$\bar\mu=1.40127148$，剪切特征值展宽 $1.942\times 10^{-2}$；
  - 16 轮：$\bar\mu=1.40143178$，展宽 $1.038\times 10^{-2}$；
  - 32 轮：$\bar\mu=1.40152492$，展宽 $5.338\times 10^{-3}$；
  - 64 轮：$\bar\mu=1.40157493$，展宽 $2.692\times 10^{-3}$（Richardson 外推得 $1.40162494$，清晰趋于 $1.40162731$）。
- **例 F（每一处“足够小”的显式不等式，`work/test_example_D_and_5.py`）**：
  - 引理 5.2（$\kappa=1/12$）：$|Z'-Z| \le \frac{\kappa}{2\sqrt3} \approx 0.024056$，显式取 $c_\kappa = \frac{12\sqrt3}{\kappa} \approx 249.42$；
  - Stage 3（$s=1/6$ 最紧端）：实测 $\tau=10^{-2}$ 时 $\max|Z-Z_{\text{ref}}|=0.02828 > 0.02406$ 不满足，而取 $\tau \le 5\times 10^{-3}$（即 $N_3 \ge 17$）时 $\min\lambda_V=0.1667 \ge 1/12$、$\max\operatorname{tr}Z=0.3533\le 11/12$、$\max|Z-Z_{\text{ref}}|=0.01414 \le 0.02406$ 全部同时满足；
  - 引理 3.2（目标 $\|w_-\|\le\varepsilon=10^{-2}$）：取 $\delta = \frac{\sqrt3}{4}\varepsilon = 4.33\times 10^{-3}$，$|N_\delta|\le (1+2/\delta)^3 \le 9.92\times 10^7$，只要 $\|\chi_2 W\| \le (\varepsilon/(4|N_\delta|))^2 = 6.35\times 10^{-22}$ 即可保证 $\|w_-\|\le 10^{-2}$。

---

## 6. 没有真正检查的内容与未跑完的程序

- **未独立重证的外部经典定理**：周期均匀化闭包与一般 $H$-收敛/$G$-闭包等价性（引自 [FM86, Milton02]）、Calderón–Zygmund $L^p$ 理论、光滑一致椭圆 PDE 正则性及 [BCO81] 零拉格朗日经典理论，本次仅核对其假设在文中全部满足，未从头重证这些经典定理。
- **未核查的外部网页提交**：引言中提到的第三方网页记录 [PC91062]（Zhang–Cui、Ma、Titov）因任务限定只使用本文件夹内文件且未联网，未做外部核查。
- **程序运行状态**：本次编写的 5 个独立脚本（`work/test_part1_2.py`, `work/test_example_A.py`, `work/test_part3_and_C.py`, `work/test_part4_and_B_E.py`, `work/test_example_D_and_5.py`, `work/test_part4_eq_and_5_3.py`）以及原始 `code/verify_upper.py`、`code/verify_lower.py` 均已完整跑通并留存日志于 `work/logs/`，**无未跑完的程序**。
