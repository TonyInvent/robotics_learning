# 从质量矩阵到最小作用量原理：机器人动力学的完整推导

## 从牛顿第二定律、刚体动能和雅可比矩阵，到拉格朗日方程与测地线

一台人形机器人，有几十个关节，每个关节都在运动，每个连杆都有质量、质心和惯性张量。

我们常常用下面这样一条方程描述它：

$$
\boxed{\mathbf M(q)\ddot q+\mathbf C(q,\dot q)\dot q+g(q)=\tau}
$$

它看起来很像牛顿第二定律：

$$F=ma.$$

但是，为什么质量变成了矩阵？为什么它是关节角度的函数？为什么即使所有关节都没有角加速度，电机也可能需要输出力矩？为什么从动能和势能出发，做几次求导，就能得到整个机器人的动力学方程？

更令人惊奇的是，机器人动力学里的质量矩阵与微分几何的度规张量有着相同的数学结构，科里奥利力和离心力则与 Christoffel 符号直接相关。

这篇文章就来打通这条知识链。

我们先从最熟悉的刚体运动入手，推导质量矩阵；然后以一条只有髋关节和膝关节的腿为例，把矩阵里的每个元素算出来；接着从变分法推导欧拉–拉格朗日方程；最后把所有东西重新组装起来，得到机器人动力学。

全文先采用固定基座、独立广义坐标的理想刚体系统，不考虑传动损耗、弹性和接触冲击。最后再讨论如何推广到 OpenSprite 这样的浮动基座人形机器人。

---

# 第一部分：质量为什么会变成矩阵？

## 1. 从一个自由度到多个自由度

对于一个沿直线运动的质点：

$$F=m\ddot x.$$

对于一个绕固定轴转动的刚体：

$$\tau=I\ddot\theta.$$

这里的 $I$ 是该刚体相对于固定转轴的**标量转动惯量**。

质量描述物体抵抗线加速度的能力，转动惯量描述物体抵抗角加速度的能力。

但是，如果机器人有两个关节呢？

$$
q=\begin{bmatrix}q_1\\q_2\end{bmatrix},
\qquad
\dot q=\begin{bmatrix}\dot q_1\\\dot q_2\end{bmatrix},
\qquad
\ddot q=\begin{bmatrix}\ddot q_1\\\ddot q_2\end{bmatrix}.
$$

与关节加速度有关的广义惯性力矩可以写成：

$$
\begin{bmatrix}\tau_{1,\mathrm{in}}\\\tau_{2,\mathrm{in}}\end{bmatrix}
=
\underbrace{\begin{bmatrix}M_{11}&M_{12}\\M_{21}&M_{22}\end{bmatrix}}_{\mathbf M(q)}
\begin{bmatrix}\ddot q_1\\\ddot q_2\end{bmatrix}.
$$

展开以后：

$$
\begin{aligned}
\tau_{1,\mathrm{in}}&=M_{11}\ddot q_1+M_{12}\ddot q_2,\\
\tau_{2,\mathrm{in}}&=M_{21}\ddot q_1+M_{22}\ddot q_2.
\end{aligned}
$$

这与标量的 $F=ma$ 相比，多出了一种非常重要的现象：惯性耦合。

即使第一个关节的角加速度为零，第二个关节的角加速度也可能要求第一个关节输出力矩。

例如，把机器人的髋关节固定住，突然让小腿加速转动，你必须对髋关节施加一个力矩，才能让大腿保持原位。

这就是非对角线元素的物理意义。

我们真正想解决的问题是：如何根据机器人连杆的几何结构、质量和惯性张量，计算出这些元素？

## 2. 为什么从动能出发？

一个质点的动能为：

$$T=\frac12m\dot x^2.$$

一个绕固定轴转动的刚体的动能为：

$$T=\frac12 I\dot\theta^2.$$

推广到具有 $n$ 个独立自由度的机器人：

$$
\boxed{T=\frac12\dot q^{\mathsf T}\mathbf M(q)\dot q}
$$

例如，对于两个自由度，由于质量矩阵对称：

$$
\begin{aligned}
T
&=\frac12
\begin{bmatrix}\dot q_1&\dot q_2\end{bmatrix}
\begin{bmatrix}M_{11}&M_{12}\\M_{12}&M_{22}\end{bmatrix}
\begin{bmatrix}\dot q_1\\\dot q_2\end{bmatrix}\\[4pt]
&=\frac12M_{11}\dot q_1^2+M_{12}\dot q_1\dot q_2
+\frac12M_{22}\dot q_2^2.
\end{aligned}
$$

这个交叉项很重要。它意味着两个关节运动产生的动能，并不总是各自独立地相加。

只要我们把所有连杆的动能写成广义速度的二次型，就可以识别出质量矩阵的每一个元素。

甚至可以把质量矩阵定义为动能关于广义速度的 Hessian 矩阵：

$$
\boxed{M_{ab}(q)=\frac{\partial^2T}{\partial\dot q_a\partial\dot q_b}}
$$

这里的偏导保持构型 $q$ 不变。

接下来，我们就从单个刚体的动能出发，找到这个二次型究竟是如何构造出来的。

# 第二部分：从刚体动能到质量矩阵

## 3. 单个刚体的动能

任意一个刚体的运动，都可以分解为两部分：

- 质心的平动；
- 刚体绕质心的转动。

设第 $i$ 个刚体的质量为 $m_i$，质心位置为 $p_i$，质心线速度为 $v_i$，角速度为 $\omega_i$。

刚体关于自身质心的惯性张量记作 $\mathbf I_i$。注意这里采用粗体，强调它是一个 $3\times3$ 的张量矩阵，而不是标量转动惯量。

于是，该刚体的动能为：

$$
\boxed{T_i=\frac12m_iv_i^{\mathsf T}v_i+
\frac12\omega_i^{\mathsf T}\mathbf I_i\omega_i}
$$

惯性张量本身可以从刚体的质量分布得到。若 $r$ 为质心到质量微元的三维位置向量，则：

$$
\mathbf I_i=\int_{\text{body }i}\left(\|r\|^2\mathbf 1_3-rr^{\mathsf T}\right)\,dm.
$$

这是单个刚体的惯性张量；而我们想求的 $\mathbf M$ 是整个机器人在关节空间里的惯性矩阵。两者不是一回事。

现在的问题是：怎样把刚体的线速度和角速度，变成关节速度 $\dot q$ 的函数？

## 4. 雅可比矩阵：从关节速度到刚体速度

第 $i$ 个刚体的质心位置可以写成：

$$p_i=p_i(q_1,q_2,\ldots,q_n).$$

使用多元函数链式法则：

$$
v_i=\frac{dp_i}{dt}
=\sum_{j=1}^n\frac{\partial p_i}{\partial q_j}\dot q_j.
$$

将各个偏导数收集成一个矩阵：

$$
\boxed{v_i=\mathbf J_{v_i}(q)\dot q}
$$

其中：

$$
\mathbf J_{v_i}=
\begin{bmatrix}
\frac{\partial x_i}{\partial q_1}&\cdots&\frac{\partial x_i}{\partial q_n}\\
\frac{\partial y_i}{\partial q_1}&\cdots&\frac{\partial y_i}{\partial q_n}\\
\frac{\partial z_i}{\partial q_1}&\cdots&\frac{\partial z_i}{\partial q_n}
\end{bmatrix}.
$$

它是一个 $3\times n$ 的矩阵。

类似地，刚体角速度也可以用关节速度表示：

$$
\boxed{\omega_i=\mathbf J_{\omega_i}(q)\dot q}
$$

角速度雅可比矩阵也是 $3\times n$ 的矩阵。

对于串联的机器人运动链，若第 $j$ 个关节是一个位于第 $i$ 个刚体上游的旋转关节，那么它对两个雅可比矩阵的贡献分别为：

$$
\mathbf J_{v_i}^{(:,j)}=z_j\times(p_i-o_j),
\qquad
\mathbf J_{\omega_i}^{(:,j)}=z_j.
$$

其中 $z_j$ 是关节旋转轴的单位向量，$o_j$ 是该轴上的一点。

这是熟悉的刚体运动公式 $v=\omega\times r$ 在关节空间中的表达。所有向量都用同一个坐标系表达。

如果第 $j$ 个关节不影响该刚体的运动，那么相应列就是零。

对于上游的移动关节，线速度雅可比的相应列为移动轴方向 $z_j$，角速度雅可比的相应列为零。

这里最核心的认识是：

> 质心位置与关节角度之间可以是复杂的非线性关系，但在某一个确定的构型下，质心速度与关节速度之间却是一个线性关系。

稍后我们会在二连杆腿的具体例子里，逐个求出雅可比矩阵的所有元素。

## 5. 将动能从笛卡尔空间映射到关节空间

单个刚体的动能为：

$$
T_i=\frac12m_iv_i^{\mathsf T}v_i+
\frac12\omega_i^{\mathsf T}\mathbf I_i\omega_i.
$$

代入：

$$v_i=\mathbf J_{v_i}\dot q,\qquad
\omega_i=\mathbf J_{\omega_i}\dot q.$$

得到：

$$
\begin{aligned}
T_i
&=\frac12m_i(\mathbf J_{v_i}\dot q)^{\mathsf T}(\mathbf J_{v_i}\dot q)\\
&\quad+\frac12(\mathbf J_{\omega_i}\dot q)^{\mathsf T}\mathbf I_i(\mathbf J_{\omega_i}\dot q).
\end{aligned}
$$

利用 $(AB)^{\mathsf T}=B^{\mathsf T}A^{\mathsf T}$：

$$
T_i=\frac12\dot q^{\mathsf T}
\underbrace{\left(
m_i\mathbf J_{v_i}^{\mathsf T}\mathbf J_{v_i}
+\mathbf J_{\omega_i}^{\mathsf T}\mathbf I_i\mathbf J_{\omega_i}
\right)}_{\mathbf M^{(i)}(q)}\dot q.
$$

注意括号中的两个矩阵都是 $n\times n$ 的矩阵。

| 惯性贡献 | 矩阵形状 |
|---|---|
| $m_i\mathbf J_{v_i}^{\mathsf T}\mathbf J_{v_i}$ | $(n\times3)(3\times n)=n\times n$ |
| $\mathbf J_{\omega_i}^{\mathsf T}\mathbf I_i\mathbf J_{\omega_i}$ | $(n\times3)(3\times3)(3\times n)=n\times n$ |

设机器人有 $N$ 个刚体，把所有刚体的动能加在一起：

$$
\begin{aligned}
T&=\sum_{i=1}^N T_i\\
&=\frac12\dot q^{\mathsf T}\left[\sum_{i=1}^N
\left(m_i\mathbf J_{v_i}^{\mathsf T}\mathbf J_{v_i}+
\mathbf J_{\omega_i}^{\mathsf T}\mathbf I_i\mathbf J_{\omega_i}\right)\right]\dot q.
\end{aligned}
$$

与 $T=\frac12\dot q^{\mathsf T}\mathbf M(q)\dot q$ 对比，得到：

$$
\boxed{\mathbf M(q)=\sum_{i=1}^N\left(
m_i\mathbf J_{v_i}^{\mathsf T}\mathbf J_{v_i}
+\mathbf J_{\omega_i}^{\mathsf T}\mathbf I_i\mathbf J_{\omega_i}
\right)}
$$

这就是机器人质量矩阵最核心的结构。

### 关于惯性张量的坐标系

如果 $\mathbf J_{\omega_i}$ 使用世界坐标系，而 URDF 中的惯性张量 $\mathbf I_i^B$ 使用惯性坐标系，那么需要先把它转换到世界坐标系：

$$\mathbf I_i(q)=\mathbf R_i(q)\mathbf I_i^B\mathbf R_i^{\mathsf T}(q).$$

这里的 $\mathbf R_i$ 是从相应惯性坐标系到世界坐标系的旋转矩阵，包含 URDF 中惯性坐标系相对于连杆坐标系的固定旋转（若有）。

因此，更完整的表达为：

$$
\boxed{\mathbf M(q)=\sum_{i=1}^N\left(
m_i\mathbf J_{v_i}^{\mathsf T}\mathbf J_{v_i}
+\mathbf J_{\omega_i}^{\mathsf T}\mathbf R_i\mathbf I_i^B\mathbf R_i^{\mathsf T}\mathbf J_{\omega_i}
\right)}
$$

这也解释了为什么每个刚体的质量和自身惯性张量都是常数，而整台机器人关节空间的质量矩阵却会随着构型变化。

## 6. 质量矩阵里的每个元素究竟是什么？

使用 $a,b$ 表示质量矩阵的行与列，则：

$$
\boxed{M_{ab}=\sum_i\left[
m_i(\mathbf J_{v_i}^{(:,a)})^{\mathsf T}\mathbf J_{v_i}^{(:,b)}
+(\mathbf J_{\omega_i}^{(:,a)})^{\mathsf T}\mathbf I_i\mathbf J_{\omega_i}^{(:,b)}
\right]}
$$

当 $a=b$ 时，得到对角线元素：

$$
M_{aa}=\sum_i\left[
m_i\|\mathbf J_{v_i}^{(:,a)}\|^2
+(\mathbf J_{\omega_i}^{(:,a)})^{\mathsf T}\mathbf I_i\mathbf J_{\omega_i}^{(:,a)}
\right].
$$

它描述其余自由度锁定时，第 $a$ 个自由度的等效惯性。

当 $a\ne b$ 时，得到非对角线元素。以平动贡献为例：

$$M_{ab}^{(i,v)}=m_i\,\mathbf J_{v_i}^{(:,a)}\cdot\mathbf J_{v_i}^{(:,b)}.$$

两个关节分别引起的质心速度方向：

- 有同向分量，内积为正；
- 相互垂直，内积为零；
- 有反向分量，内积为负。

转动部分是类似的惯性张量加权内积。最终耦合是所有刚体、平动和转动贡献的总和。

所以，质量矩阵的非对角线元素不必为正，也可能随着构型改变符号。

质量矩阵的对称性来自 $\mathbf I_i$ 的对称性以及 $\mathbf J^{\mathsf T}\mathbf I\mathbf J$ 的结构。对于独立速度坐标和非退化惯性系统，它还是正定的：

$$\dot q\ne0\quad\Longrightarrow\quad
\dot q^{\mathsf T}\mathbf M(q)\dot q=2T>0.$$

# 第三部分：亲手推导髋关节与膝关节的质量矩阵

下面不再停留于抽象公式，而是计算一条简化的机器人腿。

## 7. 定义连杆与坐标

假设髋关节固定，大腿和小腿都在二维平面中运动。

从髋关节沿大腿到膝关节，再沿小腿到小腿末端。每个连杆上的质心位于该连杆轴线上。

| 符号 | 物理含义 |
|---|---|
| $q_1$ | 大腿相对于水平 $x$ 轴的角度 |
| $q_2$ | 小腿相对于大腿的有符号角度 |
| $l_1$ | 大腿长度 |
| $l_2$ | 小腿长度 |
| $c_1$ | 大腿质心到髋关节的距离 |
| $c_2$ | 小腿质心到膝关节的距离 |
| $m_1,m_2$ | 大腿、小腿质量 |
| $I_1,I_2$ | 两连杆各自绕质心、垂直于运动平面的标量转动惯量 |

令 $x$ 轴向右，$y$ 轴向上，两关节角度的正方向为逆时针。

大腿的绝对角度为 $q_1$，小腿的绝对角度为 $q_1+q_2$。

两个质心的位置分别为：

$$
p_1=
\begin{bmatrix}
c_1\cos q_1\\
c_1\sin q_1
\end{bmatrix}
$$

$$
p_2=
\begin{bmatrix}
l_1\cos q_1+c_2\cos(q_1+q_2)\\
l_1\sin q_1+c_2\sin(q_1+q_2)
\end{bmatrix}.
$$

小腿质心的位置实际上是两个向量相加：从髋关节到膝关节的向量，再加上从膝关节到小腿质心的向量。

## 8. 求线速度雅可比矩阵（逐项推导）

我们已经知道了大腿和小腿的质心位置。接下来需要求出它们的质心速度，以便计算平动动能。

### 8.1 大腿的质心速度

先取机器人的广义坐标与广义速度：

$$q=\begin{bmatrix}q_1\\q_2\end{bmatrix},
\qquad
\dot q=\begin{bmatrix}\dot q_1\\\dot q_2\end{bmatrix}.$$

大腿质心的位置是：

$$
p_1(q)=
\begin{bmatrix}x_1\\y_1\end{bmatrix}
=
\begin{bmatrix}c_1\cos q_1\\c_1\sin q_1\end{bmatrix}.
$$

我们希望找到一个矩阵，把关节角速度转换为大腿质心的线速度：

$$
\begin{bmatrix}\dot x_1\\\dot y_1\end{bmatrix}
=\mathbf J_{v_1}(q)\begin{bmatrix}\dot q_1\\\dot q_2\end{bmatrix}.
$$

先不管雅可比矩阵，直接对质心的两个位置坐标求时间导数。

对于 $x_1$：

$$
\begin{aligned}
\dot x_1&=\frac{d}{dt}(c_1\cos q_1)\\
&=-c_1\sin q_1\cdot\dot q_1.
\end{aligned}
$$

对于 $y_1$：

$$
\begin{aligned}
\dot y_1&=\frac{d}{dt}(c_1\sin q_1)\\
&=c_1\cos q_1\cdot\dot q_1.
\end{aligned}
$$

虽然这两个公式中都没有 $\dot q_2$，但为了保持广义速度的完整形式，我们把它也写进去：

$$
\begin{cases}
\dot x_1=-c_1\sin q_1\cdot\dot q_1+0\cdot\dot q_2,\\[6pt]
\dot y_1=c_1\cos q_1\cdot\dot q_1+0\cdot\dot q_2.
\end{cases}
$$

这不就是两个关于 $\dot q_1$ 和 $\dot q_2$ 的线性方程吗？

将它们写成矩阵乘法的形式：

$$
\begin{bmatrix}
\dot x_1\\\dot y_1
\end{bmatrix}
=
\underbrace{\begin{bmatrix}
-c_1\sin q_1&0\\
c_1\cos q_1&0
\end{bmatrix}}_{\mathbf J_{v_1}}
\begin{bmatrix}\dot q_1\\\dot q_2\end{bmatrix}.
$$

于是，大腿的线速度雅可比矩阵自然就出现了：

$$
\boxed{\mathbf J_{v_1}=
\begin{bmatrix}
-c_1\sin q_1&0\\
c_1\cos q_1&0
\end{bmatrix}}
$$

**所谓雅可比矩阵，其实就是对位置求时间导数以后，将各个广义速度前面的系数收集起来所形成的矩阵。**

### 8.2 从多元函数链式法则理解这个过程

更一般地说，假如质心的两个坐标都是 $q_1$ 和 $q_2$ 的函数：

$$
\begin{cases}
x_1=x_1(q_1,q_2),\\
y_1=y_1(q_1,q_2).
\end{cases}
$$

根据多元函数的链式法则：

$$
\dot x_1=\frac{\partial x_1}{\partial q_1}\dot q_1
+\frac{\partial x_1}{\partial q_2}\dot q_2,
$$

$$
\dot y_1=\frac{\partial y_1}{\partial q_1}\dot q_1
+\frac{\partial y_1}{\partial q_2}\dot q_2.
$$

写成矩阵形式：

$$
\begin{bmatrix}\dot x_1\\\dot y_1\end{bmatrix}
=\underbrace{
\begin{bmatrix}
\frac{\partial x_1}{\partial q_1}&\frac{\partial x_1}{\partial q_2}\\[8pt]
\frac{\partial y_1}{\partial q_1}&\frac{\partial y_1}{\partial q_2}
\end{bmatrix}}_{\mathbf J_{v_1}}
\begin{bmatrix}\dot q_1\\\dot q_2\end{bmatrix}.
$$

这就是雅可比矩阵的一般定义：

$$\boxed{\mathbf J_{v_1}(q)=\frac{\partial p_1}{\partial q}}$$

对于大腿质心，四个偏导数分别是：

| | 对 $q_1$ 求偏导 | 对 $q_2$ 求偏导 |
|---|---|---|
| $x_1=c_1\cos q_1$ | $-c_1\sin q_1$ | $0$ |
| $y_1=c_1\sin q_1$ | $c_1\cos q_1$ | $0$ |

第二列是零的物理意义非常清楚：膝关节转动不会改变大腿质心的位置。

第一列则表示，当髋关节以单位角速度转动、膝关节静止时，大腿质心会产生怎样的线速度。

例如，令 $q_1=0$，大腿水平伸出，则大腿质心在髋关节的右边，雅可比矩阵的第一列为：

$$
\begin{bmatrix}0\\c_1\end{bmatrix}.
$$

髋关节逆时针转动时，大腿质心的瞬时速度竖直向上。完全符合我们的物理直觉。

### 8.3 小腿的线速度雅可比矩阵

采用完全相同的方法。

小腿质心位置为：

$$
p_2=
\begin{bmatrix}
l_1\cos q_1+c_2\cos(q_1+q_2)\\
l_1\sin q_1+c_2\sin(q_1+q_2)
\end{bmatrix}.
$$

这一次，质心的位置确实同时依赖于两个关节角度。

先对 $x_2$ 求时间导数：

$$
\begin{aligned}
\dot x_2={}&-l_1\sin q_1\cdot\dot q_1\\
&-c_2\sin(q_1+q_2)(\dot q_1+\dot q_2).
\end{aligned}
$$

展开括号，按照 $\dot q_1$ 和 $\dot q_2$ 重新整理：

$$
\begin{aligned}
\dot x_2={}&
\underbrace{[-l_1\sin q_1-c_2\sin(q_1+q_2)]}_{\dot q_1\text{ 的系数}}\dot q_1\\
&+\underbrace{[-c_2\sin(q_1+q_2)]}_{\dot q_2\text{ 的系数}}\dot q_2.
\end{aligned}
$$

同样，对 $y_2$ 求时间导数：

$$
\begin{aligned}
\dot y_2={}&l_1\cos q_1\cdot\dot q_1\\
&+c_2\cos(q_1+q_2)(\dot q_1+\dot q_2).
\end{aligned}
$$

重新整理：

$$
\begin{aligned}
\dot y_2={}&
\underbrace{[l_1\cos q_1+c_2\cos(q_1+q_2)]}_{\dot q_1\text{ 的系数}}\dot q_1\\
&+\underbrace{c_2\cos(q_1+q_2)}_{\dot q_2\text{ 的系数}}\dot q_2.
\end{aligned}
$$

为了简化书写，定义：

$$
\begin{aligned}
s_1&=\sin q_1,& s_{12}&=\sin(q_1+q_2),\\
k_1&=\cos q_1,& k_{12}&=\cos(q_1+q_2).
\end{aligned}
$$

于是：

$$
\begin{bmatrix}\dot x_2\\\dot y_2\end{bmatrix}
=
\underbrace{\begin{bmatrix}
-l_1s_1-c_2s_{12}&-c_2s_{12}\\
l_1k_1+c_2k_{12}&c_2k_{12}
\end{bmatrix}}_{\mathbf J_{v_2}}
\begin{bmatrix}\dot q_1\\\dot q_2\end{bmatrix}.
$$

最终得到小腿的线速度雅可比矩阵：

$$
\boxed{
\mathbf J_{v_2}=\begin{bmatrix}
-l_1s_1-c_2s_{12}&-c_2s_{12}\\
l_1k_1+c_2k_{12}&c_2k_{12}
\end{bmatrix}}
$$

### 8.4 从物理上理解小腿雅可比矩阵的两列

假设膝关节静止，只让髋关节以单位角速度转动：

$$\dot q_1=1,\qquad\dot q_2=0.$$

此时大腿和小腿的相对姿态不变，小腿质心随整条腿绕髋关节转动。它的速度为雅可比矩阵第一列：

$$
v_2=\begin{bmatrix}-l_1s_1-c_2s_{12}\\l_1k_1+c_2k_{12}\end{bmatrix}.
$$

这个速度垂直于髋关节到小腿质心的连线。

反过来，假设髋关节静止，只让膝关节以单位角速度转动：

$$\dot q_1=0,\qquad\dot q_2=1.$$

小腿质心便只绕膝关节转动，其速度为雅可比矩阵第二列：

$$
v_2=\begin{bmatrix}-c_2s_{12}\\c_2k_{12}\end{bmatrix}.
$$

这个速度垂直于膝关节到小腿质心的连线。

当两个关节同时运动时，小腿质心的速度就是这两个列向量的线性组合：

$$
v_2=
\underbrace{\begin{bmatrix}-l_1s_1-c_2s_{12}\\l_1k_1+c_2k_{12}\end{bmatrix}}_{\text{髋关节的贡献}}\dot q_1+
\underbrace{\begin{bmatrix}-c_2s_{12}\\c_2k_{12}\end{bmatrix}}_{\text{膝关节的贡献}}\dot q_2.
$$

这里体现了一个非常漂亮的数学思想。

尽管质心的位置与关节角度之间是一个**非线性映射**：

$$p=f(q),$$

但是，通过链式法则，在任意确定的构型下，质心速度与关节速度之间却是一个**线性映射**：

$$\boxed{\dot p=\mathbf J(q)\dot q}.$$

正是因为这个速度映射是线性的，我们才能将平动动能：

$$T_v=\frac12mv^{\mathsf T}v$$

转换为：

$$T_v=\frac12m(\mathbf J\dot q)^{\mathsf T}(\mathbf J\dot q)$$

进而得到：

$$
\boxed{
T_v=\frac12\dot q^{\mathsf T}
\underbrace{(m\mathbf J^{\mathsf T}\mathbf J)}_{\text{质量矩阵的平动贡献}}
\dot q
}
$$

这就把雅可比矩阵的推导与质量矩阵的推导无缝衔接起来了。

## 9. 求角速度雅可比矩阵

大腿的绝对旋转角度是 $q_1$，对时间求导：

$$\omega_1=\dot q_1.$$

因为机器人有两个自由度，所以仍然写成矩阵形式：

$$
\omega_1=\underbrace{\begin{bmatrix}1&0\end{bmatrix}}_{\mathbf J_{\omega_1}}
\begin{bmatrix}\dot q_1\\\dot q_2\end{bmatrix}.
$$

因此：

$$\boxed{\mathbf J_{\omega_1}=\begin{bmatrix}1&0\end{bmatrix}}.$$

小腿的绝对旋转角度是 $q_1+q_2$。对时间求导：

$$\omega_2=\dot q_1+\dot q_2.$$

所以：

$$
\omega_2=\underbrace{\begin{bmatrix}1&1\end{bmatrix}}_{\mathbf J_{\omega_2}}
\begin{bmatrix}\dot q_1\\\dot q_2\end{bmatrix},
$$

$$\boxed{\mathbf J_{\omega_2}=\begin{bmatrix}1&1\end{bmatrix}}.$$

因为这里只考虑二维平面中的旋转，角速度和转动惯量均采用垂直于运动平面的标量分量，所以角速度雅可比为 $1\times2$ 而非三维情形的 $3\times2$。

## 10. 计算大腿对质量矩阵的贡献

首先计算平动部分：

$$
\begin{aligned}
\mathbf J_{v_1}^{\mathsf T}\mathbf J_{v_1}
&=\begin{bmatrix}-c_1\sin q_1&c_1\cos q_1\\0&0\end{bmatrix}
\begin{bmatrix}-c_1\sin q_1&0\\c_1\cos q_1&0\end{bmatrix}\\[6pt]
&=\begin{bmatrix}c_1^2(\sin^2q_1+\cos^2q_1)&0\\0&0\end{bmatrix}\\[6pt]
&=\begin{bmatrix}c_1^2&0\\0&0\end{bmatrix}.
\end{aligned}
$$

所以：

$$
m_1\mathbf J_{v_1}^{\mathsf T}\mathbf J_{v_1}
=\begin{bmatrix}m_1c_1^2&0\\0&0\end{bmatrix}.
$$

转动部分：

$$
\mathbf J_{\omega_1}^{\mathsf T}I_1\mathbf J_{\omega_1}
=\begin{bmatrix}1\\0\end{bmatrix}
I_1\begin{bmatrix}1&0\end{bmatrix}
=\begin{bmatrix}I_1&0\\0&0\end{bmatrix}.
$$

两者相加：

$$\boxed{\mathbf M^{(1)}=
\begin{bmatrix}I_1+m_1c_1^2&0\\0&0\end{bmatrix}}.$$

你看，左上角就是我们熟悉的平行轴定理：

$$I_{\mathrm{hip,thigh}}=I_1+m_1c_1^2.$$

所以，平行轴定理并不是这里额外施加的一条规则；它是将质心平动动能和绕质心的转动动能映射到关节空间后自然得到的结果。

## 11. 计算小腿对质量矩阵的贡献

小腿的线速度雅可比矩阵为：

$$
\mathbf J_{v_2}=
\begin{bmatrix}-l_1s_1-c_2s_{12}&-c_2s_{12}\\l_1k_1+c_2k_{12}&c_2k_{12}\end{bmatrix}.
$$

先计算 $\mathbf J_{v_2}^{\mathsf T}\mathbf J_{v_2}$。它的每个元素都是相应两列之间的内积。

左上角：

$$
\begin{aligned}
(\mathbf J_{v_2}^{\mathsf T}\mathbf J_{v_2})_{11}
&=(l_1s_1+c_2s_{12})^2+(l_1k_1+c_2k_{12})^2\\
&=l_1^2(s_1^2+k_1^2)+c_2^2(s_{12}^2+k_{12}^2)\\
&\quad+2l_1c_2(s_1s_{12}+k_1k_{12})\\
&=l_1^2+c_2^2+2l_1c_2\cos q_2.
\end{aligned}
$$

这里用到了三角函数关系：

$$\sin A\sin B+\cos A\cos B=\cos(A-B).$$

右上角：

$$
\begin{aligned}
(\mathbf J_{v_2}^{\mathsf T}\mathbf J_{v_2})_{12}
&=(l_1s_1+c_2s_{12})c_2s_{12}
+(l_1k_1+c_2k_{12})c_2k_{12}\\
&=c_2^2+l_1c_2\cos q_2.
\end{aligned}
$$

左下角与右上角相同。

右下角：

$$
(\mathbf J_{v_2}^{\mathsf T}\mathbf J_{v_2})_{22}
=c_2^2s_{12}^2+c_2^2k_{12}^2=c_2^2.
$$

因此：

$$
\boxed{
\mathbf J_{v_2}^{\mathsf T}\mathbf J_{v_2}=
\begin{bmatrix}
l_1^2+c_2^2+2l_1c_2\cos q_2&c_2^2+l_1c_2\cos q_2\\
c_2^2+l_1c_2\cos q_2&c_2^2
\end{bmatrix}
}
$$

再计算转动部分：

$$
\mathbf J_{\omega_2}^{\mathsf T}I_2\mathbf J_{\omega_2}
=\begin{bmatrix}1\\1\end{bmatrix}
I_2\begin{bmatrix}1&1\end{bmatrix}
=\begin{bmatrix}I_2&I_2\\I_2&I_2\end{bmatrix}.
$$

这个外积结构描述了髋关节和膝关节对小腿绝对角速度的共同贡献，两关节都能改变小腿的转动动能。

## 12. 得到二连杆机器人的完整质量矩阵

把大腿、小腿的贡献相加：

$$
\boxed{
\mathbf M(q)=
\begin{bmatrix}
M_{11}&M_{12}\\
M_{12}&M_{22}
\end{bmatrix}
}
$$

其中：

$$
\boxed{
\begin{aligned}
M_{11}={}&I_1+I_2+m_1c_1^2\\
&+m_2(l_1^2+c_2^2+2l_1c_2\cos q_2),
\end{aligned}
}
$$

$$\boxed{M_{12}=M_{21}=I_2+m_2(c_2^2+l_1c_2\cos q_2)}$$

$$\boxed{M_{22}=I_2+m_2c_2^2}.$$

为后面推导方便，把常数合并为：

$$
\begin{aligned}
a&=I_1+I_2+m_1c_1^2+m_2(l_1^2+c_2^2),\\
b&=m_2l_1c_2,\\
d&=I_2+m_2c_2^2.
\end{aligned}
$$

那么质量矩阵可以简洁地写为：

$$
\boxed{\mathbf M(q)=
\begin{bmatrix}
a+2b\cos q_2&d+b\cos q_2\\
d+b\cos q_2&d
\end{bmatrix}}.
$$

注意这个模型的质量矩阵与 $q_1$ 无关，只与 $q_2$ 有关。

为什么？

改变 $q_1$ 而保持 $q_2$，相当于将整条腿在平面内刚性旋转，质量分布相对于关节转轴的惯性关系并没有改变。而改变 $q_2$，才真正改变了质量相对于髋关节的分布。

### 一个具体的数值例子

假设大腿和小腿都是长度 $0.25\ \mathrm m$、质量 $1\ \mathrm{kg}$ 的均匀细杆。忽略电机转子、减速器等额外惯量。

$$c_1=c_2=0.125\ \mathrm m,$$

$$I_1=I_2=\frac{ml^2}{12}\approx 0.005208\ \mathrm{kg\cdot m^2}.$$

计算得到：

| 膝关节角度 | $M_{11}$ | $M_{12}$ | $M_{22}$ |
|---|---:|---:|---:|
| $0^\circ$，腿伸直 | 0.166667 | 0.052083 | 0.020833 |
| $90^\circ$ | 0.104167 | 0.020833 | 0.020833 |
| $150^\circ$，腿折叠 | 0.050040 | -0.006230 | 0.020833 |

单位均为 $\mathrm{kg\cdot m^2}$。

腿伸直时，髋关节的等效惯量很大；腿折叠以后，髋关节的等效惯量明显减小。膝关节的等效惯量却不变，因为小腿相对于膝关节的质量分布没有改变。

非对角线元素甚至可以从正变负。这并不违背动能非负的要求，因为要求正定的是整个矩阵，而不是每个元素。

到这里，我们已经知道了 $\mathbf M(q)$ 是怎么来的。

但目前为止，我们只计算了动能，尚未证明为什么这个矩阵会出现在动力学方程的加速度前面。

要打通最后这一关，就需要拉格朗日力学。

---

# 第四部分：从变分法推导拉格朗日方程

## 13. 从一个数的变化到一整条曲线的变化

普通微积分研究一个数的变化。

假设有一个函数 $f(x)$，我们希望找到它的驻值。令 $x$ 发生微小变化：

$$x\longrightarrow x+\varepsilon.$$

驻值的必要条件为：

$$\frac{df}{dx}=0.$$

但是，如果我们想寻找的不是一个数，而是一整条曲线呢？

假设机器人在 $t_0$ 时刻处于一个构型，在 $t_1$ 时刻到达另一个构型。连接这两个端点的运动轨迹有无数条。

我们给每一条候选轨迹 $q(t)$ 定义一个数：

$$S[q]=\int_{t_0}^{t_1}L(q(t),\dot q(t),t)\,dt.$$

一个普通函数接收一个数或向量，输出一个数。而这样的 $S$ 接收的是一个函数，输出一个数。

它叫作**泛函（Functional）**。

变分法正是研究这样的问题：在候选函数空间里，寻找使泛函取驻值的函数。

| | 普通微积分 | 变分法 |
|---|---|---|
| 研究对象 | 数 $x$ | 曲线 $q(t)$ |
| 映射 | 函数 $f(x)$ | 泛函 $S[q]$ |
| 扰动 | $x+\varepsilon$ | $q(t)+\varepsilon\eta(t)$ |
| 驻值条件 | $df/dx=0$ | $\delta S=0$ |

## 14. 哈密顿原理：物理世界选择什么泛函？

对于通常的保守机械系统，我们定义拉格朗日量：

$$\boxed{L=T-V}$$

其中 $T$ 是动能，$V$ 是势能。

然后对时间积分：

$$
\boxed{S[q]=\int_{t_0}^{t_1}(T-V)\,dt}
$$

这个泛函叫作作用量（Action），其量纲为 $\mathrm{J\cdot s}$。

哈密顿原理（Hamilton's Principle）指出：在起止时刻、起止构型固定的条件下，真实运动轨迹使作用量的一阶变分为零：

$$\boxed{\delta S=0}.$$

它也常被称为最小作用量原理，但严格说来是**作用量驻值原理**。驻值并不保证一定是最小值。

需要明确一个逻辑边界：变分法本身并没有证明为什么自然界选择 $L=T-V$。在接下来的推导中，哈密顿原理和机械系统的拉格朗日量是物理出发点。我们将证明它们如何导出局部的动力学方程，并用熟悉的牛顿第二定律验证。

## 15. 怎样对一整条运动轨迹做微小扰动？

先考虑一个自由度。

假设待考察的轨迹为 $q(t)$。我们任意选取一个足够光滑的函数 $\eta(t)$，构造一族新的候选轨迹：

$$\boxed{q_\varepsilon(t)=q(t)+\varepsilon\eta(t)}.$$

其中：

- $\eta(t)$ 决定变形的形状；
- $\varepsilon$ 是一个普通标量，决定扰动幅度。

为了保持两端的构型不变，要求：

$$\eta(t_0)=\eta(t_1)=0.$$

除此之外，扰动函数可以任意选择。

例如，可以令：

$$\eta(t)=\sin\left(\pi\frac{t-t_0}{t_1-t_0}\right),$$

也可以选择更复杂的函数，或者只在很小一段时间内进行扰动。

对时间求导：

$$\dot q_\varepsilon(t)=\dot q(t)+\varepsilon\dot\eta(t).$$

注意，改变轨迹的同时必然会改变速度，所以两种扰动不能独立选择：

$$\delta q=\eta,\qquad\delta\dot q=\dot\eta.$$

一旦固定扰动形状 $\eta(t)$，问题就变得非常巧妙：

原来我们是在无限多条曲线中寻找驻值，现在这一族曲线仅由一个数 $\varepsilon$ 参数化，于是作用量变成普通单变量函数：

$$S(\varepsilon)=\int_{t_0}^{t_1}L(q+\varepsilon\eta,\dot q+\varepsilon\dot\eta,t)\,dt.$$

若原始轨迹 $q(t)$ 是驻值轨迹，则无论选怎样的 $\eta(t)$，都必须有：

$$
\boxed{\delta S\equiv \left.\frac{dS(\varepsilon)}{d\varepsilon}\right|_{\varepsilon=0}=0}
$$

变分法在这里又回到了我们熟悉的普通微积分。

## 16. 第一步：对作用量使用链式法则

$$
\delta S=\left.\frac{d}{d\varepsilon}
\int_{t_0}^{t_1}L(q+\varepsilon\eta,\dot q+\varepsilon\dot\eta,t)\,dt
\right|_{\varepsilon=0}.
$$

在通常的光滑性条件下，将求导移入积分内部。

由于 $L$ 同时依赖于位置和速度，因此：

$$
\begin{aligned}
\frac{\partial L}{\partial\varepsilon}
&=\frac{\partial L}{\partial q_\varepsilon}
\frac{\partial q_\varepsilon}{\partial\varepsilon}
+\frac{\partial L}{\partial\dot q_\varepsilon}
\frac{\partial\dot q_\varepsilon}{\partial\varepsilon}\\
&=\frac{\partial L}{\partial q_\varepsilon}\eta
+\frac{\partial L}{\partial\dot q_\varepsilon}\dot\eta.
\end{aligned}
$$

取 $\varepsilon=0$，得到：

$$
\boxed{
\delta S=\int_{t_0}^{t_1}
\left(\frac{\partial L}{\partial q}\eta+
\frac{\partial L}{\partial\dot q}\dot\eta\right)dt
}
$$

到这里，用到的只有链式法则。

## 17. 第二步：用分部积分转移导数

现在积分内部有两个扰动量：$\eta$ 和 $\dot\eta$。

我们希望把它们统一为 $\eta$，这样才能把任意选取的扰动函数提出来。

使用分部积分：

$$\int u\,dv=uv-\int v\,du.$$

取：

$$u=\frac{\partial L}{\partial\dot q},\qquad dv=\dot\eta\,dt,$$

就有：

$$du=\frac{d}{dt}\left(\frac{\partial L}{\partial\dot q}\right)dt,\qquad v=\eta.$$

所以：

$$
\begin{aligned}
\int_{t_0}^{t_1}\frac{\partial L}{\partial\dot q}\dot\eta\,dt
&=\left[\frac{\partial L}{\partial\dot q}\eta\right]_{t_0}^{t_1}\\
&\quad-\int_{t_0}^{t_1}
\frac{d}{dt}\left(\frac{\partial L}{\partial\dot q}\right)\eta\,dt.
\end{aligned}
$$

还记得我们构造扰动函数时施加的条件吗？

$$\eta(t_0)=\eta(t_1)=0.$$

所以边界项刚好消失：

$$\left[\frac{\partial L}{\partial\dot q}\eta\right]_{t_0}^{t_1}=0.$$

于是：

$$
\boxed{\int_{t_0}^{t_1}\frac{\partial L}{\partial\dot q}\dot\eta\,dt
=-\int_{t_0}^{t_1}\frac{d}{dt}\left(\frac{\partial L}{\partial\dot q}\right)\eta\,dt}
$$

**拉格朗日方程中那个令人困惑的结构——先对速度求偏导，再对时间求导——就是在这里产生的。**

它不是人为设计出来的形式，而是分部积分的自然结果。

将它代回一阶变分：

$$
\boxed{\delta S=\int_{t_0}^{t_1}\left[
\frac{\partial L}{\partial q}
-\frac{d}{dt}\left(\frac{\partial L}{\partial\dot q}\right)
\right]\eta(t)\,dt}
$$

## 18. 第三步：从积分条件得到局部微分方程

根据哈密顿原理：

$$
\int_{t_0}^{t_1}\left[
\frac{\partial L}{\partial q}
-\frac{d}{dt}\left(\frac{\partial L}{\partial\dot q}\right)
\right]\eta(t)\,dt=0.
$$

为什么一个积分等于零，就可以令中括号里等于零？

通常来说：

$$\int_{t_0}^{t_1}f(t)\,dt=0$$

并不意味着 $f(t)=0$，因为正负面积可能相互抵消。

但这里不一样。我们得到的是：

$$\boxed{\int_{t_0}^{t_1}f(t)\eta(t)\,dt=0}$$

而且它必须对所有满足端点条件的足够光滑的扰动函数 $\eta(t)$ 都成立。

假设连续函数 $f$ 在某一个时刻大于零，那么根据连续性，附近必然存在一小段时间，在这段时间内它始终为正。我们可以特意构造一个非负的扰动函数，只在这段时间内不为零，在其他所有地方为零。

那么：

$$\int_{t_0}^{t_1}f(t)\eta(t)\,dt>0.$$

这就与驻值条件矛盾了。

如果 $f$ 在某处为负，同样可以构造扰动得到矛盾。

于是唯一可能的结果就是：

$$f(t)\equiv0.$$

这就是变分法基本引理（Fundamental Lemma of the Calculus of Variations）。

将它用于作用量的变分式，得到：

$$
\boxed{
\frac{d}{dt}\left(\frac{\partial L}{\partial\dot q}\right)
-\frac{\partial L}{\partial q}=0
}
$$

至此，欧拉–拉格朗日方程（Euler–Lagrange Equation）推导完成。

整个过程只用到了链式法则、分部积分、固定端点的边界条件和变分法基本引理。

## 19. 验证一下：它真的能得到牛顿第二定律吗？

首先看最简单的质点。

设质量为 $m$，位置为 $x$，势能为 $V(x)$，那么：

$$L(x,\dot x)=\frac12m\dot x^2-V(x).$$

分别计算拉格朗日方程中的两项：

$$\frac{\partial L}{\partial\dot x}=m\dot x,$$

$$\frac{d}{dt}\left(\frac{\partial L}{\partial\dot x}\right)=m\ddot x,$$

$$\frac{\partial L}{\partial x}=-\frac{dV}{dx}.$$

代入得：

$$m\ddot x+\frac{dV}{dx}=0.$$

而保守力 $F=-dV/dx$，所以：

$$\boxed{F=m\ddot x}.$$

也就是说，变分法把一个有关整条轨迹的驻值条件，转化成了物体在每一个时刻都要满足的局部微分方程。

再看一个理想单摆。假设摆球质量为 $m$，摆杆无质量、长度为 $l$，广义坐标 $\theta$ 从竖直向下方向开始测量，以最低点为势能零点。

$$T=\frac12ml^2\dot\theta^2,\qquad V=mgl(1-\cos\theta).$$

因此：

$$L=\frac12ml^2\dot\theta^2-mgl(1-\cos\theta).$$

求导：

$$\frac{d}{dt}\left(\frac{\partial L}{\partial\dot\theta}\right)
=ml^2\ddot\theta,$$

$$\frac{\partial L}{\partial\theta}=-mgl\sin\theta.$$

于是：

$$ml^2\ddot\theta+mgl\sin\theta=0,$$

$$\boxed{\ddot\theta+\frac{g}{l}\sin\theta=0}.$$

有趣的是，在整个过程中，我们没有计算摆杆的拉力，也没有进行受力分解。因为选择角度作为广义坐标时，摆杆长度不变的约束已经包含在坐标定义中；理想约束力不做虚功，因而无需作为未知力显式求解。

这正是拉格朗日方法对多刚体系统非常有吸引力的地方。

## 20. 推广到多个自由度

设机器人有 $n$ 个独立广义坐标，令：

$$q_\varepsilon=q+\varepsilon\eta,
\qquad
\eta=\begin{bmatrix}\eta_1\\\eta_2\\\vdots\\\eta_n\end{bmatrix}.$$

按照完全相同的步骤，可以得到：

$$
\delta S=\int_{t_0}^{t_1}\sum_{i=1}^n
\left[\frac{\partial L}{\partial q_i}
-\frac{d}{dt}\left(\frac{\partial L}{\partial\dot q_i}\right)
\right]\eta_i(t)\,dt.
$$

每个分量的扰动函数都可以独立选取。

因此得到 $n$ 条欧拉–拉格朗日方程：

$$
\boxed{\frac{d}{dt}\left(\frac{\partial L}{\partial\dot q_i}\right)
-\frac{\partial L}{\partial q_i}=0,\qquad i=1,\ldots,n.}
$$

以列向量形式书写：

$$
\boxed{\frac{d}{dt}\left(\frac{\partial L}{\partial\dot q}\right)
-\frac{\partial L}{\partial q}=0}.
$$

## 21. 电机力矩是怎样进入拉格朗日方程的？

刚才得到的方程右边是零，因为我们从保守系统出发。

但是机器人有电机、摩擦以及外部接触力。它们通常不能全部用位置势能来描述。

我们需要引入广义力 $Q$ 所做的虚功：

$$\delta W=Q^{\mathsf T}\delta q.$$

对于一个转动关节，虚功就是：

$$\delta W_i=\tau_i\delta q_i.$$

对于施加在某个点上的外力 $F$，若该点虚位移为 $\delta p=\mathbf J\delta q$，则：

$$
\delta W=F^{\mathsf T}\delta p=F^{\mathsf T}\mathbf J\delta q
=(\mathbf J^{\mathsf T}F)^{\mathsf T}\delta q.
$$

因此，相应广义力为：

$$\boxed{Q=\mathbf J^{\mathsf T}F}.$$

注意，雅可比矩阵将广义速度映射到笛卡尔速度；其转置则将笛卡尔空间的力映射为广义力。它们正好通过功率或虚功形成对偶关系。

将哈密顿原理推广为拉格朗日–达朗贝尔原理（Lagrange–d'Alembert Principle）：

$$
\boxed{\delta S+\int_{t_0}^{t_1}Q^{\mathsf T}\delta q\,dt=0}
$$

代入前面得到的作用量变分式：

$$
\int_{t_0}^{t_1}
\left[\frac{\partial L}{\partial q}
-\frac{d}{dt}\left(\frac{\partial L}{\partial\dot q}\right)+Q\right]^{\mathsf T}\delta q\,dt=0.
$$

再利用变分法基本引理：

$$
\boxed{
\frac{d}{dt}\left(\frac{\partial L}{\partial\dot q}\right)
-\frac{\partial L}{\partial q}=Q
}
$$

若固定基座机器人的每个关节都有直接驱动，且不考虑摩擦和其他外力，则 $Q=\tau$。

于是，机器人动力学所采用的拉格朗日方程便有了完整的数学来源。

---

# 第五部分：把质量矩阵代入拉格朗日方程

## 22. 重新组装机器人的整个动力学方程

我们已经有了机器人的总动能：

$$T=\frac12\dot q^{\mathsf T}\mathbf M(q)\dot q.$$

重力势能（取竖直向上为高度正方向）：

$$V(q)=\sum_{i=1}^Nm_igz_i(q).$$

因此拉格朗日量为：

$$\boxed{L=\frac12\dot q^{\mathsf T}\mathbf M(q)\dot q-V(q)}.$$

拉格朗日方程：

$$
\frac{d}{dt}\left(\frac{\partial L}{\partial\dot q}\right)-\frac{\partial L}{\partial q}=\tau.
$$

接下来只需要做两组求导。

### 22.1 先对速度求偏导

由于 $\mathbf M$ 是对称矩阵：

$$\frac{\partial L}{\partial\dot q}=\mathbf M(q)\dot q.$$

如果不熟悉这个矩阵求导，可以写出动能：

$$T=\frac12\sum_{j,k}M_{jk}(q)\dot q_j\dot q_k,$$

对其中的第 $i$ 个速度分量求偏导：

$$
\begin{aligned}
\frac{\partial T}{\partial\dot q_i}
&=\frac12\sum_k M_{ik}\dot q_k
+\frac12\sum_j M_{ji}\dot q_j\\
&=\sum_jM_{ij}\dot q_j.
\end{aligned}
$$

所以：

$$\boxed{p=\frac{\partial L}{\partial\dot q}=\mathbf M(q)\dot q}.$$

这个量称为广义动量，是 $p=mv$ 在广义坐标中的推广。

再对时间求导：

$$
\boxed{
\frac{d}{dt}\left(\frac{\partial L}{\partial\dot q}\right)
=\mathbf M(q)\ddot q+\dot{\mathbf M}(q)\dot q
}.
$$

你看，质量矩阵出现在广义加速度前面的原因已经找到了：它是从动能求取广义动量，再对广义动量应用乘积求导法则时产生的。

但这里还有一个 $\dot{\mathbf M}\dot q$，它来自惯性矩阵随构型的变化。

### 22.2 再对位置求偏导

拉格朗日量对 $q_i$ 求偏导：

$$
\frac{\partial L}{\partial q_i}=
\frac12\dot q^{\mathsf T}\frac{\partial\mathbf M}{\partial q_i}\dot q
-\frac{\partial V}{\partial q_i}.
$$

注意，作为拉格朗日量的两个输入，$q$ 与 $\dot q$ 在这次偏导中被当作独立变量。因此不需要再对 $\dot q$ 求导。

收集成向量：

$$
\frac{\partial L}{\partial q}=
\frac12
\begin{bmatrix}
\dot q^{\mathsf T}\frac{\partial\mathbf M}{\partial q_1}\dot q\\
\vdots\\
\dot q^{\mathsf T}\frac{\partial\mathbf M}{\partial q_n}\dot q
\end{bmatrix}
-\frac{\partial V}{\partial q}.
$$

### 22.3 两组求导的结果相减

代回拉格朗日方程：

$$
\boxed{
\mathbf M\ddot q+\dot{\mathbf M}\dot q
-\frac12\begin{bmatrix}
\dot q^{\mathsf T}\frac{\partial\mathbf M}{\partial q_1}\dot q\\
\vdots\\
\dot q^{\mathsf T}\frac{\partial\mathbf M}{\partial q_n}\dot q
\end{bmatrix}
+\frac{\partial V}{\partial q}=\tau
}
$$

我们把所有与速度有关的二次项收集起来，定义：

$$
\boxed{
\mathbf C(q,\dot q)\dot q=\dot{\mathbf M}\dot q-
\frac12\begin{bmatrix}
\dot q^{\mathsf T}\frac{\partial\mathbf M}{\partial q_1}\dot q\\
\vdots\\
\dot q^{\mathsf T}\frac{\partial\mathbf M}{\partial q_n}\dot q
\end{bmatrix}
}
$$

再定义重力项：

$$\boxed{g(q)=\frac{\partial V}{\partial q}}.$$

于是，终于得到了机器人动力学的标准方程：

$$
\boxed{\mathbf M(q)\ddot q+\mathbf C(q,\dot q)\dot q+g(q)=\tau}
$$

每一项都已经有了明确的来源。

| 动力学项 | 从何而来 |
|---|---|
| $\mathbf M(q)$ | 各个刚体的动能在广义速度上的二次型 |
| $\mathbf M(q)\ddot q$ | 广义动量对时间求导中的加速度项 |
| $\mathbf C(q,\dot q)\dot q$ | 质量矩阵关于构型的导数所产生的速度二次项 |
| $g(q)$ | 势能对构型的梯度 |
| $\tau$ | 电机力矩对应的广义力 |

一个非常重要的结论是：

> 在这里采用的独立广义坐标、无显式时间依赖的自然机械系统中，只要知道完整的质量矩阵函数 $\mathbf M(q)$，就已经知道了刚体惯性产生的所有速度二次项。

$\mathbf C$ 并不是一组与 $\mathbf M$ 无关的物理参数。

## 23. 进一步展开 C：Christoffel 符号自然出现

先看动力学方程的第 $i$ 行。

广义动量的第 $i$ 个分量：

$$p_i=\sum_j M_{ij}\dot q_j.$$

对时间求导：

$$\frac{dp_i}{dt}=\sum_jM_{ij}\ddot q_j+\sum_j\dot M_{ij}\dot q_j.$$

由于 $M_{ij}$ 是构型的函数：

$$\dot M_{ij}=\sum_k\frac{\partial M_{ij}}{\partial q_k}\dot q_k.$$

于是：

$$
\frac{dp_i}{dt}=\sum_jM_{ij}\ddot q_j+
\sum_{j,k}\frac{\partial M_{ij}}{\partial q_k}\dot q_j\dot q_k.
$$

另外：

$$\frac{\partial T}{\partial q_i}=
\frac12\sum_{j,k}\frac{\partial M_{jk}}{\partial q_i}\dot q_j\dot q_k.$$

将两个速度二次项合并：

$$
(\mathbf C\dot q)_i=\sum_{j,k}
\left(\frac{\partial M_{ij}}{\partial q_k}-
\frac12\frac{\partial M_{jk}}{\partial q_i}\right)\dot q_j\dot q_k.
$$

由于 $j,k$ 都是求和指标，而且 $\dot q_j\dot q_k=\dot q_k\dot q_j$，我们可以将第一项与交换指标得到的等价表达取平均：

$$
(\mathbf C\dot q)_i=\sum_{j,k}\frac12\left(
\frac{\partial M_{ij}}{\partial q_k}
+\frac{\partial M_{ik}}{\partial q_j}
-\frac{\partial M_{jk}}{\partial q_i}
\right)\dot q_j\dot q_k.
$$

定义：

$$
\boxed{\Gamma_{ijk}=\frac12\left(
\frac{\partial M_{ij}}{\partial q_k}
+\frac{\partial M_{ik}}{\partial q_j}
-\frac{\partial M_{jk}}{\partial q_i}
\right)}
$$

这就是第一类 Christoffel 符号。

于是：

$$\boxed{(\mathbf C\dot q)_i=\sum_{j,k}\Gamma_{ijk}\dot q_j\dot q_k}.$$

一种标准的 $\mathbf C$ 矩阵定义为：

$$\boxed{C_{ij}=\sum_k\Gamma_{ijk}\dot q_k}.$$

严格来说，$\mathbf C$ 矩阵的表达并不唯一，但速度相关向量 $\mathbf C\dot q$ 是确定的。上面的构造还具有经典的反对称性质：$\dot{\mathbf M}-2\mathbf C$ 为反对称矩阵。

这不是一个突然出现的抽象数学定义。Christoffel 符号是质量矩阵三组偏导数的特定组合，它从变分法和拉格朗日方程里自然而然地产生。

# 第六部分：完成二连杆机器人的动力学方程

## 24. 计算髋膝系统的速度相关项

我们已经推导过二连杆系统的质量矩阵：

$$
\mathbf M(q)=\begin{bmatrix}
a+2b\cos q_2&d+b\cos q_2\\
d+b\cos q_2&d
\end{bmatrix}.
$$

它只依赖于 $q_2$，因此：

$$\frac{\partial\mathbf M}{\partial q_1}=\mathbf 0,$$

$$
\frac{\partial\mathbf M}{\partial q_2}=
\begin{bmatrix}
-2b\sin q_2&-b\sin q_2\\
-b\sin q_2&0
\end{bmatrix}.
$$

设 $s=b\sin q_2$，则：

$$
\dot{\mathbf M}\dot q=
\begin{bmatrix}-2s&-s\\-s&0\end{bmatrix}
\dot q_2\begin{bmatrix}\dot q_1\\\dot q_2\end{bmatrix}
=
\begin{bmatrix}
-2s\dot q_1\dot q_2-s\dot q_2^2\\
-s\dot q_1\dot q_2
\end{bmatrix}.
$$

而动能对广义坐标的偏导为：

$$
\begin{aligned}
\frac{\partial T}{\partial q_1}&=0,\\
\frac{\partial T}{\partial q_2}
&=\frac12
\begin{bmatrix}\dot q_1&\dot q_2\end{bmatrix}
\begin{bmatrix}-2s&-s\\-s&0\end{bmatrix}
\begin{bmatrix}\dot q_1\\\dot q_2\end{bmatrix}\\
&=-s\dot q_1^2-s\dot q_1\dot q_2.
\end{aligned}
$$

两项相减：

$$
\boxed{\mathbf C(q,\dot q)\dot q=
\begin{bmatrix}
-b\sin q_2(2\dot q_1\dot q_2+\dot q_2^2)\\
b\sin q_2\dot q_1^2
\end{bmatrix}}
$$

对应的一种标准 $\mathbf C$ 矩阵为：

$$
\mathbf C=
\begin{bmatrix}
-b\sin q_2\dot q_2&-b\sin q_2(\dot q_1+\dot q_2)\\
b\sin q_2\dot q_1&0
\end{bmatrix}.
$$

其中包含关节速度乘积 $\dot q_1\dot q_2$ 和速度平方 $\dot q_1^2,\dot q_2^2$。在这个关节坐标表达下，通常分别称它们为科里奥利项与离心项。

### 一个有趣的思想实验

将膝关节锁定在 $q_2=90^\circ$：

$$\dot q_2=0,\qquad\ddot q_2=0.$$

让髋关节以恒定角速度转动：

$$\dot q_1\ne0,\qquad\ddot q_1=0.$$

此时 $\mathbf M\ddot q=0$，但是：

$$
\mathbf C\dot q=
\begin{bmatrix}0\\b\dot q_1^2\end{bmatrix}.
$$

采用前面长度和质量的示例，$b=0.03125\ \mathrm{kg\cdot m^2}$。如果髋关节角速度为 $5\ \mathrm{rad/s}$，忽略重力和摩擦，膝关节必须输出：

$$\tau_2=0.03125\times5^2=0.78125\ \mathrm{N\cdot m}.$$

这个力矩完全不是由关节角加速度产生的，而是来自旋转中的惯性作用。

所以在机器人动力学里，仅有 $\mathbf M\ddot q$ 是不够的。

## 25. 计算重力项

我们之前采用 $y$ 轴竖直向上的约定，因此两个质心的高度分别为：

$$y_1=c_1\sin q_1,$$

$$y_2=l_1\sin q_1+c_2\sin(q_1+q_2).$$

取髋关节高度为势能零点：

$$
\begin{aligned}
V(q)&=m_1gy_1+m_2gy_2\\
&=g(m_1c_1+m_2l_1)\sin q_1+m_2gc_2\sin(q_1+q_2).
\end{aligned}
$$

分别求偏导：

$$
\boxed{
g(q)=\begin{bmatrix}
g(m_1c_1+m_2l_1)\cos q_1+m_2gc_2\cos(q_1+q_2)\\
m_2gc_2\cos(q_1+q_2)
\end{bmatrix}}
$$

这里 $g$ 作为标量指重力加速度的大小，而 $g(q)$ 是重力广义力矩项（即势能梯度，实际重力产生的广义力为 $-g(q)$）。

## 26. 最终的二连杆动力学

至此，所有量都已经知道：

$$\begin{aligned}
&\begin{bmatrix}
a+2b\cos q_2&d+b\cos q_2\\
d+b\cos q_2&d
\end{bmatrix}
\begin{bmatrix}\ddot q_1\\\ddot q_2\end{bmatrix}\\
&\quad+\begin{bmatrix}
-b\sin q_2(2\dot q_1\dot q_2+\dot q_2^2)\\
b\sin q_2\dot q_1^2
\end{bmatrix}\\
&\quad+\begin{bmatrix}
g(m_1c_1+m_2l_1)\cos q_1+m_2gc_2\cos(q_1+q_2)\\
m_2gc_2\cos(q_1+q_2)
\end{bmatrix}
=\begin{bmatrix}\tau_1\\\tau_2\end{bmatrix}.
\end{aligned}$$

这就是这一条简化机器人腿的完整刚体动力学方程。

给定机器人当前的构型、速度和电机力矩，就可以计算其加速度：

$$\boxed{\ddot q=\mathbf M(q)^{-1}[\tau-\mathbf C(q,\dot q)\dot q-g(q)]}.$$

这叫作正向动力学（Forward Dynamics）。

反过来，如果给定期望的加速度，就可以计算需要的力矩：

$$\boxed{\tau=\mathbf M(q)\ddot q+\mathbf C(q,\dot q)\dot q+g(q)}.$$

这叫作逆向动力学（Inverse Dynamics）。

实际的高效动力学计算通常会利用刚体递归算法与线性方程组求解，而不必真的逐项构造所有雅可比矩阵、求出每个 Christoffel 符号或显式求逆矩阵。这里逐项推导的目的是弄清物理与数学结构。

---

# 第七部分：机器人动力学与微分几何的统一

## 27. 质量矩阵其实就是一个度规张量

在微分几何中，我们用度规张量定义流形上的线元：

$$ds^2=g_{ij}(q)\,dq^i dq^j.$$

写成矩阵的形式：

$$ds^2=dq^{\mathsf T}\mathbf G(q)dq.$$

现在看看机器人的动能：

$$2T=\dot q^{\mathsf T}\mathbf M(q)\dot q.$$

两者的数学形式完全一样。

如果 $\mathbf M(q)$ 是光滑的对称正定矩阵，就可以在机器人的构型空间上定义一种黎曼度规：

$$\boxed{ds^2=dq^{\mathsf T}\mathbf M(q)dq}.$$

于是沿任意光滑轨迹运动的度规速度为：

$$\frac{ds}{dt}=\sqrt{\dot q^{\mathsf T}\mathbf M(q)\dot q},$$

$$\boxed{T=\frac12\left(\frac{ds}{dt}\right)^2}.$$

普通的欧氏度规描述空间里的几何距离，而质量矩阵定义的惯性度规描述沿不同构型方向运动所对应的动能大小。

此处的距离是惯性度量下的长度，并不是机器人末端在物理空间移动了多少米。

回忆质量矩阵中的结构：

$$\mathbf M_i=\mathbf J_i^{\mathsf T}\mathbf G_i\mathbf J_i.$$

在微分几何中，这恰好对应度规的拉回（Pullback）。

刚体运动雅可比矩阵把构型空间的速度向量映射到刚体运动空间，而表达式 $\mathbf J_i^{\mathsf T}\mathbf G_i\mathbf J_i$ 将刚体空间的惯性度规拉回到构型空间。单个刚体的拉回可能退化，但所有刚体贡献相加构成了系统的惯性度规。

这也正是之前求和公式的几何含义。

## 28. 自由运动为什么就是测地线？

假设机器人没有势能、没有外力，约束已通过独立广义坐标处理。

此时：

$$L=T.$$

作用量变成：

$$
S[q]=\int_{t_0}^{t_1}\frac12\dot q^{\mathsf T}\mathbf M(q)\dot q\,dt.
$$

这就是惯性度规下的能量泛函。其驻值曲线是以仿射参数（在此为物理时间）参数化的测地线。

从动力学方程同样可以直接看出这一点：

$$\mathbf M(q)\ddot q+\mathbf C(q,\dot q)\dot q=0.$$

利用第一类 Christoffel 符号，将第 $i$ 行写为：

$$
\sum_j M_{ij}\ddot q^j+\sum_{j,k}\Gamma_{ijk}\dot q^j\dot q^k=0.
$$

现在使用微分几何常见的上下指标记法，设 $M^{li}$ 为 $\mathbf M^{-1}$ 的第 $l,i$ 个元素，并定义第二类 Christoffel 符号：

$$\boxed{\Gamma^l{}_{jk}=\sum_i M^{li}\Gamma_{ijk}}.$$

左乘质量矩阵的逆矩阵，就得到：

$$
\boxed{\ddot q^l+\sum_{j,k}\Gamma^l{}_{jk}\dot q^j\dot q^k=0}
$$

这就是测地线方程（Geodesic Equation）。

在普通笛卡尔坐标系中，不受外力的质点做匀速直线运动：

$$\ddot x=0.$$

但是，在一般构型坐标下，即使机器人没有受到外力，广义坐标的普通二阶导数也不一定为零：

$$\ddot q=-\mathbf M^{-1}\mathbf C\dot q.$$

这是因为描述速度的坐标基向量也会发生变化。为了表示真正与惯性度规相容的速度变化率，我们需要协变导数：

$$\boxed{\frac{D\dot q^i}{dt}=\ddot q^i+\Gamma^i{}_{jk}\dot q^j\dot q^k}.$$

这里重复的 $j,k$ 指标表示求和。

于是自由运动可以写成：

$$\boxed{\frac{D\dot q}{dt}=0}.$$

速度向量沿运动轨迹平行移动，它的协变变化率为零。

这就是牛顿第一定律在构型空间中的几何推广。

值得注意的是，Christoffel 符号非零并不必然代表流形具有非零内蕴曲率。即使平坦空间，使用极坐标等非笛卡尔坐标，也会出现 Christoffel 符号。

例如，在二维平面中用极坐标描述自由质点：

$$T=\frac12m(\dot r^2+r^2\dot\theta^2),$$

$$\mathbf M(r,\theta)=\begin{bmatrix}m&0\\0&mr^2\end{bmatrix}.$$

拉格朗日方程给出：

$$\ddot r-r\dot\theta^2=0,$$

$$\ddot\theta+\frac{2}{r}\dot r\dot\theta=0\qquad(r>0).$$

尽管真实运动是一条直线，极坐标的二阶导数仍然一般不为零。这就是坐标变化造成的速度二次项。机器人构型空间则还可能具有真正的内蕴曲率。

## 29. 加上外力，得到广义的 F=ma

回到机器人动力学：

$$\mathbf M\ddot q+\mathbf C\dot q+g=\tau.$$

移项后左乘 $\mathbf M^{-1}$：

$$\ddot q+\mathbf M^{-1}\mathbf C\dot q=\mathbf M^{-1}(\tau-g).$$

由于左边正是沿轨迹的协变加速度：

$$\frac{D\dot q}{dt}=\mathbf M^{-1}(\tau-g).$$

因此：

$$\boxed{\mathbf M(q)\frac{D\dot q}{dt}=\tau-g}.$$

再看看牛顿第二定律：

$$\boxed{ma=F}.$$

它们有何等相似的结构！

| 牛顿力学 | 构型空间中的机器人动力学 |
|---|---|
| 质量 $m$ | 惯性度规 $\mathbf M(q)$ |
| 速度 $v$ | 广义速度 $\dot q$ |
| 加速度 $dv/dt$ | 协变加速度 $D\dot q/dt$ |
| 力 $F$ | 净广义力 $\tau-g$ |
| 匀速直线 | 测地线 |

严格地说，广义力是一个余向量，因为其与虚位移的配对给出虚功。质量矩阵作为度规，将切向量形式的协变加速度映射为余向量形式的广义惯性力。

这正是微分几何中的降低指标操作。

## 30. 广义动量守恒与对称性

拉格朗日方程还可以写成：

$$\dot p_i=\frac{\partial L}{\partial q_i}+Q_i,$$

其中：

$$p_i=\frac{\partial L}{\partial\dot q_i}.$$

假如一个广义坐标根本没有出现在拉格朗日量里，同时这个方向没有广义驱动力：

$$\frac{\partial L}{\partial q_i}=0,\qquad Q_i=0,$$

那么：

$$\boxed{\dot p_i=0\quad\Longrightarrow\quad p_i=\text{constant}}.$$

这是循环坐标导致广义动量守恒的结果，也是诺特定理的一个直接例子。

对称性与守恒定律之间的联系：

- 空间平移对称性对应动量守恒；
- 空间旋转对称性对应角动量守恒；
- 时间平移对称性对应能量守恒。

这里假设相应作用量确实具有该连续对称性，且没有破坏守恒的非保守外力。

例如，在我们的理想二连杆模型里，如果没有重力等位置势能，$q_1$ 不出现在拉格朗日量中。若髋关节没有外部广义力矩，则 $p_1=M_{11}\dot q_1+M_{12}\dot q_2$ 守恒。折叠膝关节改变质量矩阵，进而可以改变髋关节的角速度，而不需要改变总的广义角动量。

# 第八部分：回到 OpenSprite 的真实机械系统

## 31. 浮动基座的质量矩阵

前面推导的是一个固定髋关节的模型。

但是对于 OpenSprite 这样的真实人形机器人，骨盆本身可以在三维空间中平移和旋转。假设机器人有 $n$ 个独立关节自由度，则广义速度可以写成：

$$
\nu=\begin{bmatrix}v_b\\\omega_b\\\dot q_j\end{bmatrix}\in\mathbb R^{n+6}.
$$

其质量矩阵可以分为四块：

$$
\boxed{\mathbf M(q)=
\begin{bmatrix}
\mathbf M_{bb}&\mathbf M_{bj}\\
\mathbf M_{jb}&\mathbf M_{jj}
\end{bmatrix}}
$$

| 子矩阵 | 形状 | 物理意义 |
|---|---|---|
| $\mathbf M_{bb}$ | $6\times6$ | 固定关节时全身相对于基座的空间惯性 |
| $\mathbf M_{bj}$ | $6\times n$ | 关节加速度与基座广义惯性力的耦合 |
| $\mathbf M_{jb}$ | $n\times6$ | 基座加速度与关节广义惯性力的耦合 |
| $\mathbf M_{jj}$ | $n\times n$ | 各关节间的惯性耦合 |

这意味着，当机器人腾空时，即使没有电机直接驱动骨盆，突然挥动手臂也会影响骨盆的运动。

这就是基座与关节之间的惯性耦合。

使用广义速度的浮动基座动力学通常可写为：

$$
\boxed{\mathbf M(q)\dot\nu+h(q,\nu)=\mathbf S^{\mathsf T}\tau+\mathbf J_c^{\mathsf T}f_c}
$$

这里 $h$ 包含重力与速度相关的刚体动力学项；$\mathbf S$ 是驱动自由度的选择矩阵；$\mathbf J_c$ 将广义速度映射到接触速度；$f_c$ 是相应接触力或力旋量。

如果采用四元数描述基座姿态，构型变量与独立广义速度的维度不同，通常不能直接令 $\nu=\dot q$。此时需要额外的运动学速度映射；以上独立坐标下的 Christoffel 公式不能原样套用到任意非坐标速度基底中。

不过，惯性矩阵仍然可以从总动能构造：

$$T=\frac12\nu^{\mathsf T}\mathbf M(q)\nu.$$

只要雅可比矩阵也使用相同的广义速度定义，构造原理完全相同：

$$
\boxed{\mathbf M(q)=\sum_i\left(
m_i\mathbf J_{v_i}^{\mathsf T}\mathbf J_{v_i}
+\mathbf J_{\omega_i}^{\mathsf T}\mathbf I_i\mathbf J_{\omega_i}
\right)}.
$$

对于真正带并联踝、减速机构、转子的机器人模型，还应根据选定广义坐标处理闭链约束、传动关系和反射惯量；摩擦、弹性、驱动器动态也需要依据建模目标另行考虑。上述推导描述的是理想刚体惯性主体。

## 32. 为什么这对 Sim2Real 重要？

质量、质心与惯性张量，是 URDF 中惯性参数的来源。这些量决定构型空间中的 $\mathbf M(q)$，进一步影响速度相关项以及重力项（重力项由质量和质心决定）。

因此，如果一个连杆的质量分布发生变化，改变的不只可能是某个关节的等效惯量，还有其它关节与基座之间的惯性耦合。

这也说明，PD 参数与机械惯性不是互不相干的量。

例如，在某个构型附近，暂时忽略耦合和其他项，并将单个关节近似成：

$$I_{\mathrm{eff}}\ddot q=K_p(q_d-q)-K_d\dot q,$$

则其小信号固有频率和阻尼比为：

$$\omega_n=\sqrt{\frac{K_p}{I_{\mathrm{eff}}}},
\qquad
\zeta=\frac{K_d}{2\sqrt{K_p I_{\mathrm{eff}}}}.$$

如果腿的姿态发生变化，等效惯量随之变化，同一组 PD 参数对应的响应特性也可能改变。

这是一个局部单自由度近似，不可以替代完整的人形机器人耦合模型。但它能解释我们在实机调试中观察到的一类现象：同样的控制参数，在不同姿态下可能表现出不同的动态特性。

强化学习策略不必显式地求解这些解析方程，也可以通过仿真交互学习运动控制；但仿真所生成的轨迹依然受到动力学模型支配。因此，正确的惯性模型仍然关系到 Sim2Real。

---

# 结语：从工程走进数学，再从数学回到工程

现在，我们可以把整篇文章浓缩成一条完整的逻辑链。

**运动学：**

$$p_i=f_i(q)\quad\Longrightarrow\quad v_i=\mathbf J_{v_i}(q)\dot q.$$

**刚体动能：**

$$T_i=\frac12m_iv_i^{\mathsf T}v_i+\frac12\omega_i^{\mathsf T}\mathbf I_i\omega_i.$$

**惯性从刚体空间映射到关节空间：**

$$
\mathbf M(q)=\sum_i\left(
m_i\mathbf J_{v_i}^{\mathsf T}\mathbf J_{v_i}+
\mathbf J_{\omega_i}^{\mathsf T}\mathbf I_i\mathbf J_{\omega_i}\right).
$$

**作用量与变分法：**

$$
\delta\int_{t_0}^{t_1}(T-V)\,dt=0
\quad\Longrightarrow\quad
\frac{d}{dt}\left(\frac{\partial L}{\partial\dot q}\right)-\frac{\partial L}{\partial q}=0.
$$

**加入非保守广义力，得到机器人动力学：**

$$\boxed{\mathbf M(q)\ddot q+\mathbf C(q,\dot q)\dot q+g(q)=\tau}.$$

**微分几何：**

$$\boxed{\mathbf M(q)\frac{D\dot q}{dt}=\tau-g}.$$

无外力、无势能时，自由运动满足惯性度规下的测地线方程：

$$\boxed{\ddot q^i+\Gamma^i{}_{jk}\dot q^j\dot q^k=0}.$$

学完这一部分之后，再看机器人动力学方程，应该不再只是看到三个需要记住的矩阵或向量。

$\mathbf M$ 是由整个机器人的质量分布决定的惯性度规；$\mathbf C\dot q$ 是这个度规随构型变化产生的速度二次项；$g$ 是势能的梯度。

牛顿力学、拉格朗日力学、机器人动力学和微分几何，并不是四套彼此独立的知识。

它们只是在用不同的数学语言，描述同一个物理世界。
