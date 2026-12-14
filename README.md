# Higher abc without exceptional nondegenerate tuples

[*A conditional higher abc bound without exceptional nondegenerate tuples*](higher-abc.pdf) by Yutong Zhang and Yaoran Yang, School of Mathematics, Sichuan University.

Assuming the truncated Vojta inequality for rational points, we prove a higher abc bound for every primitive nondegenerate zero sum. The bound gives the sharp four-term exponent and implies Browkin’s strong $n$-conjecture.

[论文 PDF](higher-abc.pdf) · [LaTeX 源码](higher-abc.tex) · [计算检验](checks.py)

## 主结论

设 $n\ge 3$，$a_1,\ldots,a_n$ 为非零整数，满足

$$
a_1+\cdots+a_n=0,\qquad \gcd(a_1,\ldots,a_n)=1.
$$

若任意非空真子集对应的子和均不为零，称该元组非退化。记所有这样的本原非退化元组构成的集合为 $A(n)$，并令

$$
h(a)=\log\max_i|a_i|,\qquad
R(a)=\log\operatorname{rad}(a_1\cdots a_n),
$$

其中 $\operatorname{rad}(m)$ 为整除 $m$ 的不同正素数之积。

在有理点的截断 Vojta 不等式（假设 3.1）下，对任意 $\varepsilon>0$ 和所有 $a\in A(n)$，定理 3.2 给出

$$
h(a)\le
\left(\binom{n-1}{2}+\varepsilon\right)R(a)+O_{n,\varepsilon}(1).
$$

常数只依赖于 $n$ 和 $\varepsilon$。若各项两两互素，则即使允许真子和为零，同一估计仍成立（推论 3.3）。

## 四项、五项与六项的指数

记

$$
Q_{A(n)}=\limsup_{\substack{a\in A(n)\\ h(a)\to\infty}}
\frac{h(a)}{R(a)}.
$$

在假设 3.1 下，四项情形达到 Browkin–Brzeziński 猜想预言的值 $Q_{A(4)}=3$。下界无条件成立，取 $t=2^j$，考虑

$$
\bigl(1,t^3,-(1+t)^3,3t(1+t)\bigr).
$$

这组数的高度为 $3\log(1+t)$，对数根基至多为 $\log(1+t)+\log 6$。

对五项和六项，定理 5.2 在同一假设下给出

$$
5\le Q_{A(5)}\le 6,\qquad 7\le Q_{A(6)}\le 10.
$$

两个上极限都是有理数，且各自在一条定义于 $\mathbb Q$ 的几何整曲线上实现。具体而言，令 $H\subset\mathbb P^{n-1}$ 为零和超平面。存在有限非空的曲线族 $\mathcal C$，其中每条曲线均张成 $H$ 且有无穷多个有理点，使得

$$
Q_{A(n)}=\max_{C\in\mathcal C}
\frac{\deg C}{2g(Y_C)-2+\deg D_C}.
$$

这里 $Y_C$ 是 $C$ 的正规化，$D_C$ 是坐标超平面并在 $Y_C$ 上的约化逆像。

## 如何处理例外集

截断 Vojta 不等式在 $H$ 的一个真闭子集之外给出系数 $1+\varepsilon$。为控制例外集上的有理点，我们在每个与非退化开集相交的正维几何整分量的光滑射影消解 $Y$ 上，利用坐标截面间的全部常系数线性关系构造对数行列式。

设 $L$ 为超平面线丛的拉回，$D$ 为坐标边界的约化逆像，$r$ 为坐标截面张成空间的维数。引理 2.1 无条件给出正整数 $m\le\binom r2$，使得

$$
H^0\bigl(Y,\mathcal O_Y(m(K_Y+D))\otimes L^{-1}\bigr)\ne 0.
$$

由此可在消解上比较高度，再按维数归纳。若分量张成 $H$，命题 2.2 将 $m$ 的上界改进为 $\binom{n-\dim Y}{2}$。因此，除有限条张成 $H$ 的曲线外，系数可降至 $\binom{n-2}{2}+\varepsilon$。五项和六项时，这个系数在 $\varepsilon$ 充分小时严格低于已知下界。

## 如何检查

在项目根目录运行以下命令，使用含 AMS 宏包的 TeX Live 编译论文并解析交叉引用。

```sh
pdflatex higher-abc.tex
pdflatex higher-abc.tex
```

[计算脚本](checks.py) 仅依赖 Python 3.10 或以上版本的标准库。

```sh
python checks.py --quick
python checks.py
```

快速检查包括零和恒等式、真子和、行列式换标架及 $p$ 进逼近。完整检查还对三点边界下若干给定次数的齐次多项式关系作有限穷举。这些计算用于复核具体例子，一般性证明见论文。

## 证明来源

论文采用 [*Vojta’s conjecture and strong Bombieri–Lang*，Theorem A](https://github.com/openai/math/blob/main/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/paper.pdf) 的有理点特例作为假设。第 2 节的几何论证以及第 5 节的曲线下界均不依赖该假设。

GPT-6.3 Astra provided the proof presented in this paper. The authors revised and formalized the proof.

