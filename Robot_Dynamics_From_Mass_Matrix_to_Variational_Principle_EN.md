# From the Mass Matrix to the Principle of Least Action: A Complete Derivation of Robot Dynamics

## From Newton's Second Law, Rigid-Body Kinetic Energy, and Jacobians to the Lagrange Equations and Geodesics

A humanoid robot has dozens of joints, each capable of moving, and every link has a mass, a center of mass, and an inertia tensor.

We often describe the robot with an equation like this:

$$
\boxed{\mathbf M(q)\ddot q+\mathbf C(q,\dot q)\dot q+g(q)=\tau}
$$

It looks remarkably similar to Newton's second law:

$$F=ma.$$

But why does mass become a matrix? Why does it depend on joint angles? Why might the motors still need to produce torques even when none of the joints has angular acceleration? And how can a few differentiations of kinetic and potential energy give us the equations of motion of an entire robot?

More remarkably, the mass matrix in robot dynamics has the same mathematical structure as the metric tensor in differential geometry, while Coriolis and centrifugal forces are directly related to Christoffel symbols.

The purpose of this article is to connect all of these ideas.

We will start with familiar rigid-body motion and derive the mass matrix. We will then calculate every element of that matrix for a leg with just a hip and a knee. Next, we will derive the Euler–Lagrange equations using the calculus of variations. Finally, we will put everything together to obtain the equations of robot dynamics.

Throughout most of the article, we assume an ideal rigid-body system with a fixed base and independent generalized coordinates, neglecting transmission losses, elasticity, and contact impacts. At the end, we will discuss how to extend the model to a floating-base humanoid such as OpenSprite.

---

# Part I: Why Does Mass Become a Matrix?

## 1. From One Degree of Freedom to Multiple Degrees of Freedom

For a particle moving along a straight line:

$$F=m\ddot x.$$

For a rigid body rotating about a fixed axis:

$$\tau=I\ddot\theta.$$

Here, $I$ is the body's **scalar moment of inertia** about the fixed axis of rotation.

Mass describes an object's resistance to linear acceleration, while the moment of inertia describes its resistance to angular acceleration.

But what if our robot has two joints?

$$
q=\begin{bmatrix}q_1\\q_2\end{bmatrix},
\qquad
\dot q=\begin{bmatrix}\dot q_1\\\dot q_2\end{bmatrix},
\qquad
\ddot q=\begin{bmatrix}\ddot q_1\\\ddot q_2\end{bmatrix}.
$$

The generalized inertial torques associated with joint accelerations can be written as:

$$
\begin{bmatrix}\tau_{1,\mathrm{in}}\\\tau_{2,\mathrm{in}}\end{bmatrix}
=
\underbrace{\begin{bmatrix}M_{11}&M_{12}\\M_{21}&M_{22}\end{bmatrix}}_{\mathbf M(q)}
\begin{bmatrix}\ddot q_1\\\ddot q_2\end{bmatrix}.
$$

Expanding the matrix equation gives:

$$
\begin{aligned}
\tau_{1,\mathrm{in}}&=M_{11}\ddot q_1+M_{12}\ddot q_2,\\
\tau_{2,\mathrm{in}}&=M_{21}\ddot q_1+M_{22}\ddot q_2.
\end{aligned}
$$

Compared to the scalar equation $F=ma$, we now have a crucial new phenomenon: inertial coupling.

Even if the first joint has zero angular acceleration, accelerating the second joint may require the first joint to exert torque.

For example, hold the robot's hip joint fixed and suddenly accelerate the shank. You must exert a torque at the hip to keep the thigh in place.

That is the physical meaning of the off-diagonal elements.

The question we really want to answer is: how can we calculate these elements from the geometry, masses, and inertia tensors of the robot's links?

## 2. Why Start with Kinetic Energy?

The kinetic energy of a particle is:

$$T=\frac12m\dot x^2.$$

The kinetic energy of a rigid body rotating about a fixed axis is:

$$T=\frac12 I\dot\theta^2.$$

Generalizing to a robot with $n$ independent degrees of freedom:

$$
\boxed{T=\frac12\dot q^{\mathsf T}\mathbf M(q)\dot q}
$$

For example, using the symmetry of the mass matrix for a two-degree-of-freedom system:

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

The cross term is important. It means that the kinetic energies associated with the two joint motions cannot always be added independently.

Once we express the kinetic energy of all the links as a quadratic form in generalized velocities, we can identify every element of the mass matrix.

In fact, the mass matrix can be defined as the Hessian of kinetic energy with respect to generalized velocities:

$$
\boxed{M_{ab}(q)=\frac{\partial^2T}{\partial\dot q_a\partial\dot q_b}}
$$

These partial derivatives are taken while holding the configuration $q$ fixed.

Let us now start with the kinetic energy of a single rigid body to see exactly how this quadratic form is constructed.

# Part II: From Rigid-Body Kinetic Energy to the Mass Matrix

## 3. The Kinetic Energy of a Single Rigid Body

The motion of any rigid body can be decomposed into two parts:

- Translation of its center of mass;
- Rotation about its center of mass.

Let the $i$-th rigid body have mass $m_i$, center-of-mass position $p_i$, center-of-mass linear velocity $v_i$, and angular velocity $\omega_i$.

We denote the inertia tensor of the body about its center of mass by $\mathbf I_i$. The bold notation emphasizes that it is a $3\times3$ tensor represented as a matrix, not a scalar moment of inertia.

The kinetic energy of the body is therefore:

$$
\boxed{T_i=\frac12m_iv_i^{\mathsf T}v_i+
\frac12\omega_i^{\mathsf T}\mathbf I_i\omega_i}
$$

The inertia tensor itself can be derived from the mass distribution of the rigid body. If $r$ is the three-dimensional position vector from the center of mass to a mass element, then:

$$
\mathbf I_i=\int_{\text{body }i}\left(\|r\|^2\mathbf 1_3-rr^{\mathsf T}\right)\,dm.
$$

This is the inertia tensor of a single rigid body. The $\mathbf M$ we want to calculate, however, is the inertia matrix of the entire robot in joint space. They are two different things.

The question now is: how do we express the linear and angular velocities of a rigid body in terms of the joint velocities $\dot q$?

## 4. Jacobians: From Joint Velocities to Rigid-Body Velocities

The position of the center of mass of the $i$-th rigid body can be written as:

$$p_i=p_i(q_1,q_2,\ldots,q_n).$$

Applying the multivariable chain rule:

$$
v_i=\frac{dp_i}{dt}
=\sum_{j=1}^n\frac{\partial p_i}{\partial q_j}\dot q_j.
$$

Collecting the partial derivatives into a matrix:

$$
\boxed{v_i=\mathbf J_{v_i}(q)\dot q}
$$

where:

$$
\mathbf J_{v_i}=
\begin{bmatrix}
\frac{\partial x_i}{\partial q_1}&\cdots&\frac{\partial x_i}{\partial q_n}\\
\frac{\partial y_i}{\partial q_1}&\cdots&\frac{\partial y_i}{\partial q_n}\\
\frac{\partial z_i}{\partial q_1}&\cdots&\frac{\partial z_i}{\partial q_n}
\end{bmatrix}.
$$

It is a $3\times n$ matrix.

Similarly, the angular velocity of the rigid body can be expressed in terms of the joint velocities:

$$
\boxed{\omega_i=\mathbf J_{\omega_i}(q)\dot q}
$$

The angular velocity Jacobian is also a $3\times n$ matrix.

For a serial robot kinematic chain, if joint $j$ is a revolute joint upstream of rigid body $i$, its contributions to the two Jacobians are:

$$
\mathbf J_{v_i}^{(:,j)}=z_j\times(p_i-o_j),
\qquad
\mathbf J_{\omega_i}^{(:,j)}=z_j.
$$

Here, $z_j$ is a unit vector along the joint's rotation axis, and $o_j$ is a point on that axis.

This is the familiar rigid-body kinematic equation $v=\omega\times r$, expressed in joint space. All vectors must be expressed in the same coordinate frame.

If joint $j$ does not affect the motion of the body, the corresponding columns are zero.

For an upstream prismatic joint, the corresponding column of the linear velocity Jacobian is the translation-axis direction $z_j$, and the corresponding column of the angular velocity Jacobian is zero.

The central insight is this:

> The relationship between center-of-mass position and joint angles may be a complicated nonlinear relationship. At any given configuration, however, the relationship between center-of-mass velocity and joint velocity is linear.

Later, in our two-link leg example, we will calculate every element of these Jacobians explicitly.

## 5. Mapping Kinetic Energy from Cartesian Space to Joint Space

The kinetic energy of a single rigid body is:

$$
T_i=\frac12m_iv_i^{\mathsf T}v_i+
\frac12\omega_i^{\mathsf T}\mathbf I_i\omega_i.
$$

Substitute:

$$v_i=\mathbf J_{v_i}\dot q,\qquad
\omega_i=\mathbf J_{\omega_i}\dot q.$$

This gives:

$$
\begin{aligned}
T_i
&=\frac12m_i(\mathbf J_{v_i}\dot q)^{\mathsf T}(\mathbf J_{v_i}\dot q)\\
&\quad+\frac12(\mathbf J_{\omega_i}\dot q)^{\mathsf T}\mathbf I_i(\mathbf J_{\omega_i}\dot q).
\end{aligned}
$$

Using $(AB)^{\mathsf T}=B^{\mathsf T}A^{\mathsf T}$:

$$
T_i=\frac12\dot q^{\mathsf T}
\underbrace{\left(
m_i\mathbf J_{v_i}^{\mathsf T}\mathbf J_{v_i}
+\mathbf J_{\omega_i}^{\mathsf T}\mathbf I_i\mathbf J_{\omega_i}
\right)}_{\mathbf M^{(i)}(q)}\dot q.
$$

Notice that both matrices inside the parentheses are $n\times n$ matrices.

| Inertial contribution | Matrix dimensions |
|---|---|
| $m_i\mathbf J_{v_i}^{\mathsf T}\mathbf J_{v_i}$ | $(n\times3)(3\times n)=n\times n$ |
| $\mathbf J_{\omega_i}^{\mathsf T}\mathbf I_i\mathbf J_{\omega_i}$ | $(n\times3)(3\times3)(3\times n)=n\times n$ |

Suppose the robot consists of $N$ rigid bodies. Adding all of their kinetic energies:

$$
\begin{aligned}
T&=\sum_{i=1}^N T_i\\
&=\frac12\dot q^{\mathsf T}\left[\sum_{i=1}^N
\left(m_i\mathbf J_{v_i}^{\mathsf T}\mathbf J_{v_i}+
\mathbf J_{\omega_i}^{\mathsf T}\mathbf I_i\mathbf J_{\omega_i}\right)\right]\dot q.
\end{aligned}
$$

Comparing this with $T=\frac12\dot q^{\mathsf T}\mathbf M(q)\dot q$, we obtain:

$$
\boxed{\mathbf M(q)=\sum_{i=1}^N\left(
m_i\mathbf J_{v_i}^{\mathsf T}\mathbf J_{v_i}
+\mathbf J_{\omega_i}^{\mathsf T}\mathbf I_i\mathbf J_{\omega_i}
\right)}
$$

This is the fundamental structure of the robot mass matrix.

### A Note on the Coordinate Frame of the Inertia Tensor

If $\mathbf J_{\omega_i}$ is expressed in the world frame, while the inertia tensor $\mathbf I_i^B$ specified in the URDF is expressed in the inertial frame of the link, we must first transform it to the world frame:

$$\mathbf I_i(q)=\mathbf R_i(q)\mathbf I_i^B\mathbf R_i^{\mathsf T}(q).$$

Here, $\mathbf R_i$ is the rotation matrix from the relevant inertial frame to the world frame, including any fixed rotation of the URDF inertial frame relative to the link frame.

The more explicit expression is therefore:

$$
\boxed{\mathbf M(q)=\sum_{i=1}^N\left(
m_i\mathbf J_{v_i}^{\mathsf T}\mathbf J_{v_i}
+\mathbf J_{\omega_i}^{\mathsf T}\mathbf R_i\mathbf I_i^B\mathbf R_i^{\mathsf T}\mathbf J_{\omega_i}
\right)}
$$

This also explains why the mass and body-frame inertia tensor of every rigid body are constant, while the joint-space mass matrix of the entire robot changes with its configuration.

## 6. What Does Each Element of the Mass Matrix Represent?

Let $a,b$ denote the row and column indices of the mass matrix. Then:

$$
\boxed{M_{ab}=\sum_i\left[
m_i(\mathbf J_{v_i}^{(:,a)})^{\mathsf T}\mathbf J_{v_i}^{(:,b)}
+(\mathbf J_{\omega_i}^{(:,a)})^{\mathsf T}\mathbf I_i\mathbf J_{\omega_i}^{(:,b)}
\right]}
$$

For $a=b$, we obtain a diagonal element:

$$
M_{aa}=\sum_i\left[
m_i\|\mathbf J_{v_i}^{(:,a)}\|^2
+(\mathbf J_{\omega_i}^{(:,a)})^{\mathsf T}\mathbf I_i\mathbf J_{\omega_i}^{(:,a)}
\right].
$$

It describes the effective inertia of degree of freedom $a$ when all other degrees of freedom are locked.

For $a\ne b$, we obtain an off-diagonal element. Consider the translational contribution:

$$M_{ab}^{(i,v)}=m_i\,\mathbf J_{v_i}^{(:,a)}\cdot\mathbf J_{v_i}^{(:,b)}.$$

For the center-of-mass velocities induced separately by the two joints:

- If the vectors have components in the same direction, their dot product is positive;
- If they are perpendicular, their dot product is zero;
- If they oppose one another, their dot product is negative.

The rotational contribution is a similar inner product weighted by the inertia tensor. The net coupling is the sum of the translational and rotational contributions of all rigid bodies.

The off-diagonal elements of the mass matrix therefore need not be positive, and may even change sign with the configuration.

The symmetry of the mass matrix follows from the symmetry of $\mathbf I_i$ and the structure $\mathbf J^{\mathsf T}\mathbf I\mathbf J$. For independent velocity coordinates and a nondegenerate inertial system, the mass matrix is also positive definite:

$$\dot q\ne0\quad\Longrightarrow\quad
\dot q^{\mathsf T}\mathbf M(q)\dot q=2T>0.$$

# Part III: Deriving the Mass Matrix of a Hip–Knee System by Hand

Let us move beyond the abstract formulas and calculate the mass matrix of a simplified robot leg.

## 7. Defining the Links and Coordinates

Assume the hip is fixed and both the thigh and shank move in a two-dimensional plane.

The thigh extends from the hip to the knee, and the shank extends from the knee to its distal end. The center of mass of each link lies along its longitudinal axis.

| Symbol | Physical meaning |
|---|---|
| $q_1$ | Angle of the thigh relative to the horizontal $x$-axis |
| $q_2$ | Signed angle of the shank relative to the thigh |
| $l_1$ | Length of the thigh |
| $l_2$ | Length of the shank |
| $c_1$ | Distance from the hip joint to the thigh's center of mass |
| $c_2$ | Distance from the knee joint to the shank's center of mass |
| $m_1,m_2$ | Masses of the thigh and shank |
| $I_1,I_2$ | Scalar moments of inertia of the links about their respective centers of mass, perpendicular to the plane of motion |

Let the $x$-axis point to the right and the $y$-axis point upward. Counterclockwise rotation is positive for both joints.

The absolute angle of the thigh is $q_1$, and that of the shank is $q_1+q_2$.

The positions of the two centers of mass are:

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

The position of the shank's center of mass is simply the sum of two vectors: the vector from the hip to the knee, and the vector from the knee to the shank's center of mass.

## 8. Deriving the Linear Velocity Jacobians, Element by Element

We already know the positions of the thigh and shank centers of mass. Now we need to find their velocities so that we can calculate their translational kinetic energies.

### 8.1 The Velocity of the Thigh's Center of Mass

First, take the robot's generalized coordinates and generalized velocities:

$$q=\begin{bmatrix}q_1\\q_2\end{bmatrix},
\qquad
\dot q=\begin{bmatrix}\dot q_1\\\dot q_2\end{bmatrix}.$$

The position of the thigh's center of mass is:

$$
p_1(q)=
\begin{bmatrix}x_1\\y_1\end{bmatrix}
=
\begin{bmatrix}c_1\cos q_1\\c_1\sin q_1\end{bmatrix}.
$$

We want to find a matrix that maps joint angular velocities to the linear velocity of the thigh's center of mass:

$$
\begin{bmatrix}\dot x_1\\\dot y_1\end{bmatrix}
=\mathbf J_{v_1}(q)\begin{bmatrix}\dot q_1\\\dot q_2\end{bmatrix}.
$$

For now, forget about the Jacobian. Let us simply differentiate the two coordinates of the center-of-mass position with respect to time.

For $x_1$:

$$
\begin{aligned}
\dot x_1&=\frac{d}{dt}(c_1\cos q_1)\\
&=-c_1\sin q_1\cdot\dot q_1.
\end{aligned}
$$

For $y_1$:

$$
\begin{aligned}
\dot y_1&=\frac{d}{dt}(c_1\sin q_1)\\
&=c_1\cos q_1\cdot\dot q_1.
\end{aligned}
$$

Neither equation contains $\dot q_2$, but to preserve the complete form of the generalized velocity vector, let us include it explicitly:

$$
\begin{cases}
\dot x_1=-c_1\sin q_1\cdot\dot q_1+0\cdot\dot q_2,\\[6pt]
\dot y_1=c_1\cos q_1\cdot\dot q_1+0\cdot\dot q_2.
\end{cases}
$$

Aren't these simply two linear equations in $\dot q_1$ and $\dot q_2$?

Writing them in matrix form:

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

The linear velocity Jacobian of the thigh emerges naturally:

$$
\boxed{\mathbf J_{v_1}=
\begin{bmatrix}
-c_1\sin q_1&0\\
c_1\cos q_1&0
\end{bmatrix}}
$$

**The Jacobian is simply the matrix formed by collecting the coefficients of the generalized velocities after differentiating position with respect to time.**

### 8.2 Understanding the Process Through the Multivariable Chain Rule

More generally, suppose both coordinates of the center of mass are functions of $q_1$ and $q_2$:

$$
\begin{cases}
x_1=x_1(q_1,q_2),\\
y_1=y_1(q_1,q_2).
\end{cases}
$$

According to the multivariable chain rule:

$$
\dot x_1=\frac{\partial x_1}{\partial q_1}\dot q_1
+\frac{\partial x_1}{\partial q_2}\dot q_2,
$$

$$
\dot y_1=\frac{\partial y_1}{\partial q_1}\dot q_1
+\frac{\partial y_1}{\partial q_2}\dot q_2.
$$

Writing this in matrix form:

$$
\begin{bmatrix}\dot x_1\\\dot y_1\end{bmatrix}
=\underbrace{
\begin{bmatrix}
\frac{\partial x_1}{\partial q_1}&\frac{\partial x_1}{\partial q_2}\\[8pt]
\frac{\partial y_1}{\partial q_1}&\frac{\partial y_1}{\partial q_2}
\end{bmatrix}}_{\mathbf J_{v_1}}
\begin{bmatrix}\dot q_1\\\dot q_2\end{bmatrix}.
$$

This is the general definition of the Jacobian:

$$\boxed{\mathbf J_{v_1}(q)=\frac{\partial p_1}{\partial q}}$$

For the thigh's center of mass, the four partial derivatives are:

| | Partial derivative with respect to $q_1$ | Partial derivative with respect to $q_2$ |
|---|---|---|
| $x_1=c_1\cos q_1$ | $-c_1\sin q_1$ | $0$ |
| $y_1=c_1\sin q_1$ | $c_1\cos q_1$ | $0$ |

The physical meaning of the zero second column is perfectly clear: rotating the knee joint does not change the position of the thigh's center of mass.

The first column tells us the linear velocity of the thigh's center of mass when the hip rotates at unit angular velocity while the knee remains stationary.

For example, let $q_1=0$, so the thigh extends horizontally. Its center of mass lies to the right of the hip, and the first column of the Jacobian becomes:

$$
\begin{bmatrix}0\\c_1\end{bmatrix}.
$$

When the hip rotates counterclockwise, the instantaneous velocity of the thigh's center of mass points vertically upward. This agrees perfectly with our physical intuition.

### 8.3 The Linear Velocity Jacobian of the Shank

We use exactly the same method.

The position of the shank's center of mass is:

$$
p_2=
\begin{bmatrix}
l_1\cos q_1+c_2\cos(q_1+q_2)\\
l_1\sin q_1+c_2\sin(q_1+q_2)
\end{bmatrix}.
$$

This time, the position of the center of mass really does depend on both joint angles.

First, differentiate $x_2$ with respect to time:

$$
\begin{aligned}
\dot x_2={}&-l_1\sin q_1\cdot\dot q_1\\
&-c_2\sin(q_1+q_2)(\dot q_1+\dot q_2).
\end{aligned}
$$

Expand the parentheses and regroup the terms according to $\dot q_1$ and $\dot q_2$:

$$
\begin{aligned}
\dot x_2={}&
 \underbrace{[-l_1\sin q_1-c_2\sin(q_1+q_2)]}_{\text{coefficient of }\dot q_1}\dot q_1\\
&+\underbrace{[-c_2\sin(q_1+q_2)]}_{\text{coefficient of }\dot q_2}\dot q_2.
\end{aligned}
$$

Similarly, differentiate $y_2$ with respect to time:

$$
\begin{aligned}
\dot y_2={}&l_1\cos q_1\cdot\dot q_1\\
&+c_2\cos(q_1+q_2)(\dot q_1+\dot q_2).
\end{aligned}
$$

Regroup the terms:

$$
\begin{aligned}
\dot y_2={}&
 \underbrace{[l_1\cos q_1+c_2\cos(q_1+q_2)]}_{\text{coefficient of }\dot q_1}\dot q_1\\
&+\underbrace{c_2\cos(q_1+q_2)}_{\text{coefficient of }\dot q_2}\dot q_2.
\end{aligned}
$$

For notational convenience, define:

$$
\begin{aligned}
s_1&=\sin q_1,& s_{12}&=\sin(q_1+q_2),\\
k_1&=\cos q_1,& k_{12}&=\cos(q_1+q_2).
\end{aligned}
$$

Then:

$$
\begin{bmatrix}\dot x_2\\\dot y_2\end{bmatrix}
=
\underbrace{\begin{bmatrix}
-l_1s_1-c_2s_{12}&-c_2s_{12}\\
l_1k_1+c_2k_{12}&c_2k_{12}
\end{bmatrix}}_{\mathbf J_{v_2}}
\begin{bmatrix}\dot q_1\\\dot q_2\end{bmatrix}.
$$

Finally, we obtain the linear velocity Jacobian of the shank:

$$
\boxed{
\mathbf J_{v_2}=\begin{bmatrix}
-l_1s_1-c_2s_{12}&-c_2s_{12}\\
l_1k_1+c_2k_{12}&c_2k_{12}
\end{bmatrix}}
$$

### 8.4 The Physical Meaning of the Two Columns of the Shank Jacobian

Suppose the knee remains stationary and only the hip rotates at unit angular velocity:

$$\dot q_1=1,\qquad\dot q_2=0.$$

The relative orientation of the thigh and shank stays unchanged, and the shank's center of mass rotates with the entire leg about the hip. Its velocity is the first column of the Jacobian:

$$
v_2=\begin{bmatrix}-l_1s_1-c_2s_{12}\\l_1k_1+c_2k_{12}\end{bmatrix}.
$$

This velocity is perpendicular to the line connecting the hip to the shank's center of mass.

Conversely, suppose the hip remains stationary and only the knee rotates at unit angular velocity:

$$\dot q_1=0,\qquad\dot q_2=1.$$

The shank's center of mass now rotates only about the knee. Its velocity is the second column of the Jacobian:

$$
v_2=\begin{bmatrix}-c_2s_{12}\\c_2k_{12}\end{bmatrix}.
$$

This velocity is perpendicular to the line connecting the knee to the shank's center of mass.

When both joints move simultaneously, the velocity of the shank's center of mass is simply a linear combination of these two column vectors:

$$
v_2=
\underbrace{\begin{bmatrix}-l_1s_1-c_2s_{12}\\l_1k_1+c_2k_{12}\end{bmatrix}}_{\text{hip contribution}}\dot q_1+
\underbrace{\begin{bmatrix}-c_2s_{12}\\c_2k_{12}\end{bmatrix}}_{\text{knee contribution}}\dot q_2.
$$

This reveals a beautiful mathematical idea.

Although the relationship between center-of-mass position and joint angles is a **nonlinear mapping**:

$$p=f(q),$$

Through the chain rule, the relationship between center-of-mass velocity and joint velocity, at any given configuration, is a **linear mapping**:

$$\boxed{\dot p=\mathbf J(q)\dot q}.$$

It is precisely because this velocity mapping is linear that we can transform the translational kinetic energy:

$$T_v=\frac12mv^{\mathsf T}v$$

into:

$$T_v=\frac12m(\mathbf J\dot q)^{\mathsf T}(\mathbf J\dot q)$$

and obtain:

$$
\boxed{
T_v=\frac12\dot q^{\mathsf T}
\underbrace{(m\mathbf J^{\mathsf T}\mathbf J)}_{\text{translational contribution to the mass matrix}}
\dot q
}
$$

This seamlessly connects the derivation of the Jacobian to the derivation of the mass matrix.

## 9. Deriving the Angular Velocity Jacobians

The absolute orientation angle of the thigh is $q_1$. Differentiating with respect to time gives:

$$\omega_1=\dot q_1.$$

Since the robot has two degrees of freedom, we again write this in matrix form:

$$
\omega_1=\underbrace{\begin{bmatrix}1&0\end{bmatrix}}_{\mathbf J_{\omega_1}}
\begin{bmatrix}\dot q_1\\\dot q_2\end{bmatrix}.
$$

Therefore:

$$\boxed{\mathbf J_{\omega_1}=\begin{bmatrix}1&0\end{bmatrix}}.$$

The absolute orientation angle of the shank is $q_1+q_2$. Differentiating with respect to time:

$$\omega_2=\dot q_1+\dot q_2.$$

Hence:

$$
\omega_2=\underbrace{\begin{bmatrix}1&1\end{bmatrix}}_{\mathbf J_{\omega_2}}
\begin{bmatrix}\dot q_1\\\dot q_2\end{bmatrix},
$$

$$\boxed{\mathbf J_{\omega_2}=\begin{bmatrix}1&1\end{bmatrix}}.$$

Because we are considering rotation in a two-dimensional plane, we use the scalar components of angular velocity and moment of inertia about the axis perpendicular to the plane. The angular velocity Jacobians are therefore $1\times2$, rather than the $3\times2$ matrices of the three-dimensional case.

## 10. Calculating the Thigh's Contribution to the Mass Matrix

First, calculate the translational part:

$$
\begin{aligned}
\mathbf J_{v_1}^{\mathsf T}\mathbf J_{v_1}
&=\begin{bmatrix}-c_1\sin q_1&c_1\cos q_1\\0&0\end{bmatrix}
\begin{bmatrix}-c_1\sin q_1&0\\c_1\cos q_1&0\end{bmatrix}\\[6pt]
&=\begin{bmatrix}c_1^2(\sin^2q_1+\cos^2q_1)&0\\0&0\end{bmatrix}\\[6pt]
&=\begin{bmatrix}c_1^2&0\\0&0\end{bmatrix}.
\end{aligned}
$$

Therefore:

$$
m_1\mathbf J_{v_1}^{\mathsf T}\mathbf J_{v_1}
=\begin{bmatrix}m_1c_1^2&0\\0&0\end{bmatrix}.
$$

The rotational part is:

$$
\mathbf J_{\omega_1}^{\mathsf T}I_1\mathbf J_{\omega_1}
=\begin{bmatrix}1\\0\end{bmatrix}
I_1\begin{bmatrix}1&0\end{bmatrix}
=\begin{bmatrix}I_1&0\\0&0\end{bmatrix}.
$$

Adding the two contributions:

$$\boxed{\mathbf M^{(1)}=
\begin{bmatrix}I_1+m_1c_1^2&0\\0&0\end{bmatrix}}.$$

Notice that the upper-left element is exactly the familiar parallel-axis theorem:

$$I_{\mathrm{hip,thigh}}=I_1+m_1c_1^2.$$

The parallel-axis theorem is not an additional rule imposed on our calculation. It emerges naturally when we map the translational kinetic energy of the center of mass and the rotational kinetic energy about the center of mass into joint space.

## 11. Calculating the Shank's Contribution to the Mass Matrix

The linear velocity Jacobian of the shank is:

$$
\mathbf J_{v_2}=
\begin{bmatrix}-l_1s_1-c_2s_{12}&-c_2s_{12}\\l_1k_1+c_2k_{12}&c_2k_{12}\end{bmatrix}.
$$

First, calculate $\mathbf J_{v_2}^{\mathsf T}\mathbf J_{v_2}$. Each element is the dot product of the corresponding two columns.

The upper-left element:

$$
\begin{aligned}
(\mathbf J_{v_2}^{\mathsf T}\mathbf J_{v_2})_{11}
&=(l_1s_1+c_2s_{12})^2+(l_1k_1+c_2k_{12})^2\\
&=l_1^2(s_1^2+k_1^2)+c_2^2(s_{12}^2+k_{12}^2)\\
&\quad+2l_1c_2(s_1s_{12}+k_1k_{12})\\
&=l_1^2+c_2^2+2l_1c_2\cos q_2.
\end{aligned}
$$

Here, we used the trigonometric identity:

$$\sin A\sin B+\cos A\cos B=\cos(A-B).$$

The upper-right element:

$$
\begin{aligned}
(\mathbf J_{v_2}^{\mathsf T}\mathbf J_{v_2})_{12}
&=(l_1s_1+c_2s_{12})c_2s_{12}
+(l_1k_1+c_2k_{12})c_2k_{12}\\
&=c_2^2+l_1c_2\cos q_2.
\end{aligned}
$$

The lower-left element is the same as the upper-right element.

The lower-right element:

$$
(\mathbf J_{v_2}^{\mathsf T}\mathbf J_{v_2})_{22}
=c_2^2s_{12}^2+c_2^2k_{12}^2=c_2^2.
$$

Therefore:

$$
\boxed{
\mathbf J_{v_2}^{\mathsf T}\mathbf J_{v_2}=
\begin{bmatrix}
l_1^2+c_2^2+2l_1c_2\cos q_2&c_2^2+l_1c_2\cos q_2\\
c_2^2+l_1c_2\cos q_2&c_2^2
\end{bmatrix}
}
$$

Now calculate the rotational contribution:

$$
\mathbf J_{\omega_2}^{\mathsf T}I_2\mathbf J_{\omega_2}
=\begin{bmatrix}1\\1\end{bmatrix}
I_2\begin{bmatrix}1&1\end{bmatrix}
=\begin{bmatrix}I_2&I_2\\I_2&I_2\end{bmatrix}.
$$

This outer-product structure captures the joint contribution of the hip and knee to the absolute angular velocity of the shank. Both joints can change the shank's rotational kinetic energy.

## 12. The Complete Mass Matrix of the Two-Link Robot

Adding the contributions of the thigh and shank:

$$
\boxed{
\mathbf M(q)=
\begin{bmatrix}
M_{11}&M_{12}\\
M_{12}&M_{22}
\end{bmatrix}
}
$$

where:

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

For convenience in the following derivations, combine the constant parameters:

$$
\begin{aligned}
a&=I_1+I_2+m_1c_1^2+m_2(l_1^2+c_2^2),\\
b&=m_2l_1c_2,\\
d&=I_2+m_2c_2^2.
\end{aligned}
$$

The mass matrix can now be written compactly as:

$$
\boxed{\mathbf M(q)=
\begin{bmatrix}
a+2b\cos q_2&d+b\cos q_2\\
d+b\cos q_2&d
\end{bmatrix}}.
$$

Notice that the mass matrix of this model is independent of $q_1$ and depends only on $q_2$.

Why?

Changing $q_1$ while holding $q_2$ fixed amounts to rotating the whole leg as a rigid assembly in the plane. The inertial relationships between the mass distribution and the joint axes do not change. Changing $q_2$, on the other hand, changes how mass is distributed relative to the hip.

### A Concrete Numerical Example

Assume that both the thigh and shank are uniform slender rods of length $0.25\ \mathrm m$ and mass $1\ \mathrm{kg}$. Neglect additional inertia from motor rotors, gearboxes, and so on.

$$c_1=c_2=0.125\ \mathrm m,$$

$$I_1=I_2=\frac{ml^2}{12}\approx 0.005208\ \mathrm{kg\cdot m^2}.$$

The calculated results are:

| Knee angle | $M_{11}$ | $M_{12}$ | $M_{22}$ |
|---|---:|---:|---:|
| $0^\circ$, straight leg | 0.166667 | 0.052083 | 0.020833 |
| $90^\circ$ | 0.104167 | 0.020833 | 0.020833 |
| $150^\circ$, folded leg | 0.050040 | -0.006230 | 0.020833 |

All entries are in $\mathrm{kg\cdot m^2}$.

When the leg is straight, the effective inertia at the hip is large. Folding the leg substantially reduces the effective inertia at the hip. The effective inertia at the knee, however, remains unchanged, because the mass distribution of the shank relative to the knee has not changed.

The off-diagonal element can even change from positive to negative. This does not violate the nonnegativity of kinetic energy: it is the entire matrix that must be positive definite, not each individual element.

At this point, we know where $\mathbf M(q)$ comes from.

So far, however, we have only calculated kinetic energy. We have not yet shown why this matrix appears in front of acceleration in the equations of motion.

To make that final connection, we need Lagrangian mechanics.

---

# Part IV: Deriving the Lagrange Equations from the Calculus of Variations

## 13. From Varying a Number to Varying an Entire Curve

Ordinary calculus studies how a numerical quantity changes.

Suppose we have a function $f(x)$ and want to find a stationary point. Let $x$ undergo a small variation:

$$x\longrightarrow x+\varepsilon.$$

The necessary condition for a stationary point is:

$$\frac{df}{dx}=0.$$

But what if we are not looking for a number, but an entire curve?

Suppose a robot starts at one configuration at time $t_0$ and reaches another at time $t_1$. Infinitely many possible trajectories connect these two endpoints.

For each candidate trajectory $q(t)$, we define a number:

$$S[q]=\int_{t_0}^{t_1}L(q(t),\dot q(t),t)\,dt.$$

An ordinary scalar-valued function takes a number or vector as its input and returns a number. The object $S$ takes an entire function as its input and returns a number.

It is called a **functional**.

The calculus of variations studies precisely this kind of problem: finding a function, from a space of candidate functions, for which a functional is stationary.

| | Ordinary calculus | Calculus of variations |
|---|---|---|
| Object of study | Number $x$ | Curve $q(t)$ |
| Mapping | Function $f(x)$ | Functional $S[q]$ |
| Variation | $x+\varepsilon$ | $q(t)+\varepsilon\eta(t)$ |
| Stationarity condition | $df/dx=0$ | $\delta S=0$ |

## 14. Hamilton's Principle: Which Functional Does Nature Choose?

For a conventional conservative mechanical system, we define the Lagrangian:

$$\boxed{L=T-V}$$

Here, $T$ is kinetic energy and $V$ is potential energy.

Integrate it with respect to time:

$$
\boxed{S[q]=\int_{t_0}^{t_1}(T-V)\,dt}
$$

This functional is called the action, with units of $\mathrm{J\cdot s}$.

Hamilton's principle states that, for fixed initial and final times and configurations, the actual trajectory makes the first variation of the action vanish:

$$\boxed{\delta S=0}.$$

Although it is often called the principle of least action, the more precise term is the **principle of stationary action**. Stationarity does not necessarily imply a minimum.

We should make one logical distinction clear: the calculus of variations does not, by itself, prove why nature chooses $L=T-V$. In the following derivation, Hamilton's principle and the mechanical Lagrangian are our physical starting points. We will show how they yield the local equations of motion, and verify the result using the familiar Newton's second law.

## 15. How Do We Vary an Entire Trajectory?

First, consider a system with one degree of freedom.

Let $q(t)$ be the trajectory under consideration. Choose an arbitrary sufficiently smooth function $\eta(t)$ and construct a family of new candidate trajectories:

$$\boxed{q_\varepsilon(t)=q(t)+\varepsilon\eta(t)}.$$

Here:

- $\eta(t)$ determines the shape of the deformation;
- $\varepsilon$ is an ordinary scalar that determines the magnitude of the variation.

To keep both endpoint configurations fixed, require:

$$\eta(t_0)=\eta(t_1)=0.$$

Apart from these conditions, the variation function can be chosen arbitrarily.

For example, we might choose:

$$\eta(t)=\sin\left(\pi\frac{t-t_0}{t_1-t_0}\right),$$

We could equally choose a more complicated function or one that is nonzero only over a very short time interval.

Differentiate with respect to time:

$$\dot q_\varepsilon(t)=\dot q(t)+\varepsilon\dot\eta(t).$$

Notice that changing the trajectory necessarily changes its velocity. The two variations cannot be chosen independently:

$$\delta q=\eta,\qquad\delta\dot q=\dot\eta.$$

Once the shape of the variation $\eta(t)$ is fixed, something elegant happens:

Originally, we were searching for a stationary point among infinitely many curves. Now this family of curves is parameterized by one number, $\varepsilon$, and the action becomes an ordinary function of one variable:

$$S(\varepsilon)=\int_{t_0}^{t_1}L(q+\varepsilon\eta,\dot q+\varepsilon\dot\eta,t)\,dt.$$

If the original trajectory $q(t)$ is stationary, then for every admissible choice of $\eta(t)$, we must have:

$$
\boxed{\delta S\equiv \left.\frac{dS(\varepsilon)}{d\varepsilon}\right|_{\varepsilon=0}=0}
$$

At this point, the calculus of variations has brought us back to familiar ordinary calculus.

## 16. Step One: Apply the Chain Rule to the Action

$$
\delta S=\left.\frac{d}{d\varepsilon}
\int_{t_0}^{t_1}L(q+\varepsilon\eta,\dot q+\varepsilon\dot\eta,t)\,dt
\right|_{\varepsilon=0}.
$$

Under the usual smoothness conditions, move the differentiation inside the integral.

Because $L$ depends on both position and velocity:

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

Evaluating at $\varepsilon=0$, we obtain:

$$
\boxed{
\delta S=\int_{t_0}^{t_1}
\left(\frac{\partial L}{\partial q}\eta+
\frac{\partial L}{\partial\dot q}\dot\eta\right)dt
}
$$

So far, the only tool we have used is the chain rule.

## 17. Step Two: Transfer the Derivative by Integration by Parts

We now have two variation terms inside the integral: $\eta$ and $\dot\eta$.

We want both to involve $\eta$, so that we can factor out the arbitrarily chosen variation function.

Use integration by parts:

$$\int u\,dv=uv-\int v\,du.$$

Choose:

$$u=\frac{\partial L}{\partial\dot q},\qquad dv=\dot\eta\,dt,$$

Then:

$$du=\frac{d}{dt}\left(\frac{\partial L}{\partial\dot q}\right)dt,\qquad v=\eta.$$

Therefore:

$$
\begin{aligned}
\int_{t_0}^{t_1}\frac{\partial L}{\partial\dot q}\dot\eta\,dt
&=\left[\frac{\partial L}{\partial\dot q}\eta\right]_{t_0}^{t_1}\\
&\quad-\int_{t_0}^{t_1}
\frac{d}{dt}\left(\frac{\partial L}{\partial\dot q}\right)\eta\,dt.
\end{aligned}
$$

Remember the conditions we imposed when constructing the variation function?

$$\eta(t_0)=\eta(t_1)=0.$$

The boundary term therefore vanishes:

$$\left[\frac{\partial L}{\partial\dot q}\eta\right]_{t_0}^{t_1}=0.$$

Hence:

$$
\boxed{\int_{t_0}^{t_1}\frac{\partial L}{\partial\dot q}\dot\eta\,dt
=-\int_{t_0}^{t_1}\frac{d}{dt}\left(\frac{\partial L}{\partial\dot q}\right)\eta\,dt}
$$

**The seemingly puzzling structure of the Lagrange equations—first taking a partial derivative with respect to velocity and then taking a time derivative—arises precisely at this step.**

It is not an artificially designed form. It follows naturally from integration by parts.

Substitute this result back into the first variation:

$$
\boxed{\delta S=\int_{t_0}^{t_1}\left[
\frac{\partial L}{\partial q}
-\frac{d}{dt}\left(\frac{\partial L}{\partial\dot q}\right)
\right]\eta(t)\,dt}
$$

## 18. Step Three: From an Integral Condition to a Local Differential Equation

According to Hamilton's principle:

$$
\int_{t_0}^{t_1}\left[
\frac{\partial L}{\partial q}
-\frac{d}{dt}\left(\frac{\partial L}{\partial\dot q}\right)
\right]\eta(t)\,dt=0.
$$

Why does an integral being zero allow us to conclude that the expression in square brackets is zero?

Ordinarily:

$$\int_{t_0}^{t_1}f(t)\,dt=0$$

does not imply that $f(t)=0$, because positive and negative areas may cancel.

But the situation here is different. What we have obtained is:

$$\boxed{\int_{t_0}^{t_1}f(t)\eta(t)\,dt=0}$$

Moreover, this must hold for every sufficiently smooth variation function $\eta(t)$ satisfying the endpoint conditions.

Suppose the continuous function $f$ is positive at some instant. By continuity, there must be a small interval around that instant over which it remains positive. We can deliberately construct a nonnegative variation function that is nonzero only within that interval and zero everywhere else.

Then:

$$\int_{t_0}^{t_1}f(t)\eta(t)\,dt>0.$$

This contradicts the stationarity condition.

If $f$ is negative somewhere, we can construct a variation that yields a contradiction in the same way.

The only possible conclusion is:

$$f(t)\equiv0.$$

This is the fundamental lemma of the calculus of variations.

Applying it to the first variation of the action yields:

$$
\boxed{
\frac{d}{dt}\left(\frac{\partial L}{\partial\dot q}\right)
-\frac{\partial L}{\partial q}=0
}
$$

We have now derived the Euler–Lagrange equation.

The entire process required only the chain rule, integration by parts, fixed-endpoint boundary conditions, and the fundamental lemma of the calculus of variations.

## 19. A Sanity Check: Does It Really Give Us Newton's Second Law?

First, consider the simplest possible particle.

Let its mass be $m$, its position $x$, and its potential energy $V(x)$. Then:

$$L(x,\dot x)=\frac12m\dot x^2-V(x).$$

Calculate the two terms of the Lagrange equation separately:

$$\frac{\partial L}{\partial\dot x}=m\dot x,$$

$$\frac{d}{dt}\left(\frac{\partial L}{\partial\dot x}\right)=m\ddot x,$$

$$\frac{\partial L}{\partial x}=-\frac{dV}{dx}.$$

Substituting gives:

$$m\ddot x+\frac{dV}{dx}=0.$$

Since the conservative force is $F=-dV/dx$, we obtain:

$$\boxed{F=m\ddot x}.$$

In other words, the calculus of variations converts a stationarity condition on an entire trajectory into a local differential equation that the object must satisfy at every instant.

Now consider an ideal simple pendulum. Let the bob have mass $m$ and the massless rod have length $l$. Let the generalized coordinate $\theta$ be measured from the vertically downward direction, with zero potential energy at the lowest point.

$$T=\frac12ml^2\dot\theta^2,\qquad V=mgl(1-\cos\theta).$$

Therefore:

$$L=\frac12ml^2\dot\theta^2-mgl(1-\cos\theta).$$

Differentiating:

$$\frac{d}{dt}\left(\frac{\partial L}{\partial\dot\theta}\right)
=ml^2\ddot\theta,$$

$$\frac{\partial L}{\partial\theta}=-mgl\sin\theta.$$

We obtain:

$$ml^2\ddot\theta+mgl\sin\theta=0,$$

$$\boxed{\ddot\theta+\frac{g}{l}\sin\theta=0}.$$

Interestingly, we never had to calculate the tension in the rod or decompose the forces into components. Choosing the angle as our generalized coordinate already incorporates the constant-length constraint. Ideal constraint forces do no virtual work, so they need not be solved for explicitly as unknown forces.

This is one of the reasons the Lagrangian approach is so attractive for multibody systems.

## 20. Generalizing to Multiple Degrees of Freedom

Suppose the robot has $n$ independent generalized coordinates. Let:

$$q_\varepsilon=q+\varepsilon\eta,
\qquad
\eta=\begin{bmatrix}\eta_1\\\eta_2\\\vdots\\\eta_n\end{bmatrix}.$$

Following exactly the same steps leads to:

$$
\delta S=\int_{t_0}^{t_1}\sum_{i=1}^n
\left[\frac{\partial L}{\partial q_i}
-\frac{d}{dt}\left(\frac{\partial L}{\partial\dot q_i}\right)
\right]\eta_i(t)\,dt.
$$

The variation function for each component can be chosen independently.

We therefore obtain $n$ Euler–Lagrange equations:

$$
\boxed{\frac{d}{dt}\left(\frac{\partial L}{\partial\dot q_i}\right)
-\frac{\partial L}{\partial q_i}=0,\qquad i=1,\ldots,n.}
$$

Writing them in column-vector form:

$$
\boxed{\frac{d}{dt}\left(\frac{\partial L}{\partial\dot q}\right)
-\frac{\partial L}{\partial q}=0}.
$$

## 21. How Do Motor Torques Enter the Lagrange Equations?

The right-hand side of the equation we just derived is zero because we began with a conservative system.

A robot, however, has motors, friction, and external contact forces. These cannot generally all be described by a position-dependent potential energy.

We need to introduce the virtual work done by the generalized force $Q$:

$$\delta W=Q^{\mathsf T}\delta q.$$

At a revolute joint, the virtual work is simply:

$$\delta W_i=\tau_i\delta q_i.$$

For an external force $F$ applied at a point whose virtual displacement is $\delta p=\mathbf J\delta q$, we have:

$$
\delta W=F^{\mathsf T}\delta p=F^{\mathsf T}\mathbf J\delta q
=(\mathbf J^{\mathsf T}F)^{\mathsf T}\delta q.
$$

The corresponding generalized force is therefore:

$$\boxed{Q=\mathbf J^{\mathsf T}F}.$$

Notice that the Jacobian maps generalized velocities to Cartesian velocities, while its transpose maps Cartesian forces to generalized forces. They form a dual relationship through power or virtual work.

Generalize Hamilton's principle to the Lagrange–d'Alembert principle:

$$
\boxed{\delta S+\int_{t_0}^{t_1}Q^{\mathsf T}\delta q\,dt=0}
$$

Substitute the first variation of the action derived earlier:

$$
\int_{t_0}^{t_1}
\left[\frac{\partial L}{\partial q}
-\frac{d}{dt}\left(\frac{\partial L}{\partial\dot q}\right)+Q\right]^{\mathsf T}\delta q\,dt=0.
$$

Apply the fundamental lemma of the calculus of variations once again:

$$
\boxed{
\frac{d}{dt}\left(\frac{\partial L}{\partial\dot q}\right)
-\frac{\partial L}{\partial q}=Q
}
$$

If every joint of a fixed-base robot is directly actuated and we neglect friction and other external forces, then $Q=\tau$.

We have now established the mathematical origin of the Lagrange equations used in robot dynamics.

---

# Part V: Substituting the Mass Matrix into the Lagrange Equations

## 22. Assembling the Complete Equations of Robot Dynamics

We already have the robot's total kinetic energy:

$$T=\frac12\dot q^{\mathsf T}\mathbf M(q)\dot q.$$

The gravitational potential energy, taking the vertically upward direction as positive, is:

$$V(q)=\sum_{i=1}^Nm_igz_i(q).$$

The Lagrangian is therefore:

$$\boxed{L=\frac12\dot q^{\mathsf T}\mathbf M(q)\dot q-V(q)}.$$

The Lagrange equations are:

$$
\frac{d}{dt}\left(\frac{\partial L}{\partial\dot q}\right)-\frac{\partial L}{\partial q}=\tau.
$$

All that remains is to perform two sets of differentiations.

### 22.1 First, Take the Partial Derivative with Respect to Velocity

Because $\mathbf M$ is symmetric:

$$\frac{\partial L}{\partial\dot q}=\mathbf M(q)\dot q.$$

If this matrix differentiation is unfamiliar, we can write the kinetic energy explicitly:

$$T=\frac12\sum_{j,k}M_{jk}(q)\dot q_j\dot q_k,$$

Take the partial derivative with respect to velocity component $i$:

$$
\begin{aligned}
\frac{\partial T}{\partial\dot q_i}
&=\frac12\sum_k M_{ik}\dot q_k
+\frac12\sum_j M_{ji}\dot q_j\\
&=\sum_jM_{ij}\dot q_j.
\end{aligned}
$$

Therefore:

$$\boxed{p=\frac{\partial L}{\partial\dot q}=\mathbf M(q)\dot q}.$$

This quantity is called generalized momentum, the generalization of $p=mv$ to generalized coordinates.

Now differentiate with respect to time:

$$
\boxed{
\frac{d}{dt}\left(\frac{\partial L}{\partial\dot q}\right)
=\mathbf M(q)\ddot q+\dot{\mathbf M}(q)\dot q
}.
$$

We have found the reason the mass matrix appears in front of the generalized acceleration: it arises when we obtain the generalized momentum from the kinetic energy and then apply the product rule to its time derivative.

But there is also a term $\dot{\mathbf M}\dot q$, which comes from the change in the inertia matrix with configuration.

### 22.2 Next, Take the Partial Derivative with Respect to Position

Differentiate the Lagrangian with respect to $q_i$:

$$
\frac{\partial L}{\partial q_i}=
\frac12\dot q^{\mathsf T}\frac{\partial\mathbf M}{\partial q_i}\dot q
-\frac{\partial V}{\partial q_i}.
$$

Notice that, as the two inputs of the Lagrangian, $q$ and $\dot q$ are treated as independent variables when taking this partial derivative. We therefore do not need to differentiate $\dot q$.

Collect the components into a vector:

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

### 22.3 Subtract the Two Results

Substitute the results into the Lagrange equations:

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

Collect all quadratic velocity terms and define:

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

Define the gravity term:

$$\boxed{g(q)=\frac{\partial V}{\partial q}}.$$

We have finally arrived at the standard equation of robot dynamics:

$$
\boxed{\mathbf M(q)\ddot q+\mathbf C(q,\dot q)\dot q+g(q)=\tau}
$$

Every term now has a clear origin.

| Dynamics term | Origin |
|---|---|
| $\mathbf M(q)$ | The quadratic form of the rigid bodies' kinetic energy in generalized velocities |
| $\mathbf M(q)\ddot q$ | The acceleration term in the time derivative of generalized momentum |
| $\mathbf C(q,\dot q)\dot q$ | Quadratic velocity terms arising from the configuration derivatives of the mass matrix |
| $g(q)$ | The gradient of potential energy with respect to configuration |
| $\tau$ | Generalized forces corresponding to motor torques |

This leads to a fundamental conclusion:

> For the natural mechanical system considered here, with independent generalized coordinates and no explicit time dependence, knowing the complete mass matrix function $\mathbf M(q)$ is sufficient to determine all quadratic velocity terms arising from rigid-body inertia.

$\mathbf C$ is not a collection of physical parameters independent of $\mathbf M$.

## 23. Expanding C Further: The Natural Emergence of Christoffel Symbols

Consider the $i$-th row of the equations of motion.

The $i$-th component of generalized momentum is:

$$p_i=\sum_j M_{ij}\dot q_j.$$

Differentiating with respect to time:

$$\frac{dp_i}{dt}=\sum_jM_{ij}\ddot q_j+\sum_j\dot M_{ij}\dot q_j.$$

Since $M_{ij}$ is a function of configuration:

$$\dot M_{ij}=\sum_k\frac{\partial M_{ij}}{\partial q_k}\dot q_k.$$

Therefore:

$$
\frac{dp_i}{dt}=\sum_jM_{ij}\ddot q_j+
\sum_{j,k}\frac{\partial M_{ij}}{\partial q_k}\dot q_j\dot q_k.
$$

In addition:

$$\frac{\partial T}{\partial q_i}=
\frac12\sum_{j,k}\frac{\partial M_{jk}}{\partial q_i}\dot q_j\dot q_k.$$

Combining the two quadratic velocity terms:

$$
(\mathbf C\dot q)_i=\sum_{j,k}
\left(\frac{\partial M_{ij}}{\partial q_k}-
\frac12\frac{\partial M_{jk}}{\partial q_i}\right)\dot q_j\dot q_k.
$$

Since $j,k$ are both summation indices and $\dot q_j\dot q_k=\dot q_k\dot q_j$, we can symmetrize the first term by averaging it with the equivalent expression obtained by exchanging the indices:

$$
(\mathbf C\dot q)_i=\sum_{j,k}\frac12\left(
\frac{\partial M_{ij}}{\partial q_k}
+\frac{\partial M_{ik}}{\partial q_j}
-\frac{\partial M_{jk}}{\partial q_i}
\right)\dot q_j\dot q_k.
$$

Define:

$$
\boxed{\Gamma_{ijk}=\frac12\left(
\frac{\partial M_{ij}}{\partial q_k}
+\frac{\partial M_{ik}}{\partial q_j}
-\frac{\partial M_{jk}}{\partial q_i}
\right)}
$$

These are the Christoffel symbols of the first kind.

Therefore:

$$\boxed{(\mathbf C\dot q)_i=\sum_{j,k}\Gamma_{ijk}\dot q_j\dot q_k}.$$

One standard definition of the matrix $\mathbf C$ is:

$$\boxed{C_{ij}=\sum_k\Gamma_{ijk}\dot q_k}.$$

Strictly speaking, the matrix representation $\mathbf C$ is not unique, but the velocity-dependent vector $\mathbf C\dot q$ is determined. The construction above also has the classical skew-symmetry property: $\dot{\mathbf M}-2\mathbf C$ is skew-symmetric.

This is not an abstract mathematical definition introduced out of nowhere. Christoffel symbols are a particular combination of three sets of partial derivatives of the mass matrix, emerging naturally from the calculus of variations and the Lagrange equations.

# Part VI: Completing the Dynamics of the Two-Link Robot

## 24. Calculating the Velocity-Dependent Terms of the Hip–Knee System

We have already derived the mass matrix of the two-link system:

$$
\mathbf M(q)=\begin{bmatrix}
a+2b\cos q_2&d+b\cos q_2\\
d+b\cos q_2&d
\end{bmatrix}.
$$

It depends only on $q_2$, so:

$$\frac{\partial\mathbf M}{\partial q_1}=\mathbf 0,$$

$$
\frac{\partial\mathbf M}{\partial q_2}=
\begin{bmatrix}
-2b\sin q_2&-b\sin q_2\\
-b\sin q_2&0
\end{bmatrix}.
$$

Let $s=b\sin q_2$. Then:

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

The partial derivatives of kinetic energy with respect to the generalized coordinates are:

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

Subtracting the two terms:

$$
\boxed{\mathbf C(q,\dot q)\dot q=
\begin{bmatrix}
-b\sin q_2(2\dot q_1\dot q_2+\dot q_2^2)\\
b\sin q_2\dot q_1^2
\end{bmatrix}}
$$

One corresponding standard $\mathbf C$ matrix is:

$$
\mathbf C=
\begin{bmatrix}
-b\sin q_2\dot q_2&-b\sin q_2(\dot q_1+\dot q_2)\\
b\sin q_2\dot q_1&0
\end{bmatrix}.
$$

This includes a product of joint velocities $\dot q_1\dot q_2$ and squared velocities $\dot q_1^2,\dot q_2^2$. In this joint-coordinate representation, these are generally called Coriolis and centrifugal terms, respectively.

### An Interesting Thought Experiment

Lock the knee at $q_2=90^\circ$:

$$\dot q_2=0,\qquad\ddot q_2=0.$$

Let the hip rotate at a constant angular velocity:

$$\dot q_1\ne0,\qquad\ddot q_1=0.$$

At this instant, $\mathbf M\ddot q=0$, yet:

$$
\mathbf C\dot q=
\begin{bmatrix}0\\b\dot q_1^2\end{bmatrix}.
$$

Using the lengths and masses from our earlier example, $b=0.03125\ \mathrm{kg\cdot m^2}$. If the hip angular velocity is $5\ \mathrm{rad/s}$, neglecting gravity and friction, the knee must exert:

$$\tau_2=0.03125\times5^2=0.78125\ \mathrm{N\cdot m}.$$

This torque does not arise from joint angular acceleration at all; it arises from inertial effects during rotation.

This is why $\mathbf M\ddot q$ alone is insufficient to describe robot dynamics.

## 25. Calculating the Gravity Term

We previously chose the $y$-axis to point vertically upward, so the heights of the two centers of mass are:

$$y_1=c_1\sin q_1,$$

$$y_2=l_1\sin q_1+c_2\sin(q_1+q_2).$$

Taking the height of the hip joint as the zero of potential energy:

$$
\begin{aligned}
V(q)&=m_1gy_1+m_2gy_2\\
&=g(m_1c_1+m_2l_1)\sin q_1+m_2gc_2\sin(q_1+q_2).
\end{aligned}
$$

Taking the partial derivatives:

$$
\boxed{
g(q)=\begin{bmatrix}
g(m_1c_1+m_2l_1)\cos q_1+m_2gc_2\cos(q_1+q_2)\\
m_2gc_2\cos(q_1+q_2)
\end{bmatrix}}
$$

Here, the scalar $g$ denotes the magnitude of gravitational acceleration, while $g(q)$ is the generalized gravity torque term (the potential energy gradient; gravity itself produces generalized forces of $-g(q)$).

## 26. The Final Two-Link Dynamics

All the quantities are now known:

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

This is the complete rigid-body equation of motion of our simplified robot leg.

Given the robot's current configuration, velocity, and motor torques, we can calculate its acceleration:

$$\boxed{\ddot q=\mathbf M(q)^{-1}[\tau-\mathbf C(q,\dot q)\dot q-g(q)]}.$$

This is called forward dynamics.

Conversely, if we specify a desired acceleration, we can calculate the required torques:

$$\boxed{\tau=\mathbf M(q)\ddot q+\mathbf C(q,\dot q)\dot q+g(q)}.$$

This is called inverse dynamics.

Efficient dynamics computations in practice usually exploit recursive rigid-body algorithms and linear system solvers. They do not necessarily construct every Jacobian explicitly, evaluate every Christoffel symbol, or form an explicit matrix inverse. The purpose of our element-by-element derivation is to understand the physical and mathematical structure.

---

# Part VII: Unifying Robot Dynamics and Differential Geometry

## 27. The Mass Matrix Is a Metric Tensor

In differential geometry, we use a metric tensor to define the line element on a manifold:

$$ds^2=g_{ij}(q)\,dq^i dq^j.$$

Written in matrix form:

$$ds^2=dq^{\mathsf T}\mathbf G(q)dq.$$

Now look at the robot's kinetic energy:

$$2T=\dot q^{\mathsf T}\mathbf M(q)\dot q.$$

The two expressions have exactly the same mathematical form.

If $\mathbf M(q)$ is smooth, symmetric, and positive definite, it defines a Riemannian metric on the robot's configuration space:

$$\boxed{ds^2=dq^{\mathsf T}\mathbf M(q)dq}.$$

The speed along any smooth trajectory, measured by this metric, is therefore:

$$\frac{ds}{dt}=\sqrt{\dot q^{\mathsf T}\mathbf M(q)\dot q},$$

$$\boxed{T=\frac12\left(\frac{ds}{dt}\right)^2}.$$

The ordinary Euclidean metric describes geometric distances in space, whereas the inertial metric defined by the mass matrix measures the kinetic energy associated with motion in different directions of configuration space.

Distance here refers to length under the inertial metric, not the distance in meters traveled by the robot's end effector in physical space.

Recall the structure of the mass matrix:

$$\mathbf M_i=\mathbf J_i^{\mathsf T}\mathbf G_i\mathbf J_i.$$

In differential geometry, this corresponds exactly to the pullback of a metric.

The rigid-body motion Jacobian maps velocity vectors from configuration space into the rigid body's motion space. The expression $\mathbf J_i^{\mathsf T}\mathbf G_i\mathbf J_i$ pulls the inertial metric of that motion space back into configuration space. The pullback for an individual rigid body may be degenerate, but the contributions of all rigid bodies add together to form the inertial metric of the system.

This is precisely the geometric meaning of our earlier summation formula.

## 28. Why Is Free Motion a Geodesic?

Assume the robot has no potential energy and no external forces, and that its constraints have already been incorporated through independent generalized coordinates.

In this case:

$$L=T.$$

The action becomes:

$$
S[q]=\int_{t_0}^{t_1}\frac12\dot q^{\mathsf T}\mathbf M(q)\dot q\,dt.
$$

This is the energy functional associated with the inertial metric. Its stationary trajectories are geodesics with an affine parameter (physical time, in this case).

We can also see this directly from the equations of motion:

$$\mathbf M(q)\ddot q+\mathbf C(q,\dot q)\dot q=0.$$

Using Christoffel symbols of the first kind, write the $i$-th row as:

$$
\sum_j M_{ij}\ddot q^j+\sum_{j,k}\Gamma_{ijk}\dot q^j\dot q^k=0.
$$

Now adopt the upper- and lower-index notation common in differential geometry. Let $M^{li}$ be element $(l,i)$ of $\mathbf M^{-1}$, and define the Christoffel symbols of the second kind:

$$\boxed{\Gamma^l{}_{jk}=\sum_i M^{li}\Gamma_{ijk}}.$$

Premultiplying by the inverse of the mass matrix yields:

$$
\boxed{\ddot q^l+\sum_{j,k}\Gamma^l{}_{jk}\dot q^j\dot q^k=0}
$$

This is the geodesic equation.

In ordinary Cartesian coordinates, a particle subjected to no external force moves along a straight line at constant velocity:

$$\ddot x=0.$$

In general configuration coordinates, however, even when the robot is subject to no external forces, the ordinary second derivatives of the generalized coordinates need not vanish:

$$\ddot q=-\mathbf M^{-1}\mathbf C\dot q.$$

This is because the coordinate basis vectors used to describe velocity also change. To represent the rate of change of velocity in a way that is compatible with the inertial metric, we need the covariant derivative:

$$\boxed{\frac{D\dot q^i}{dt}=\ddot q^i+\Gamma^i{}_{jk}\dot q^j\dot q^k}.$$

Here, repeated indices $j,k$ imply summation.

Free motion can therefore be written as:

$$\boxed{\frac{D\dot q}{dt}=0}.$$

The velocity vector is parallel transported along the trajectory; its covariant rate of change is zero.

This is a geometric generalization of Newton's first law to configuration space.

It is worth noting that nonzero Christoffel symbols do not necessarily imply nonzero intrinsic curvature of the manifold. Even in flat space, non-Cartesian coordinates such as polar coordinates can give rise to Christoffel symbols.

For example, describe the free motion of a particle in a two-dimensional plane using polar coordinates:

$$T=\frac12m(\dot r^2+r^2\dot\theta^2),$$

$$\mathbf M(r,\theta)=\begin{bmatrix}m&0\\0&mr^2\end{bmatrix}.$$

The Lagrange equations give:

$$\ddot r-r\dot\theta^2=0,$$

$$\ddot\theta+\frac{2}{r}\dot r\dot\theta=0\qquad(r>0).$$

Although the actual trajectory is a straight line, the second derivatives of the polar coordinates are generally nonzero. These quadratic velocity terms arise from the coordinate representation. A robot's configuration space may additionally have genuine intrinsic curvature.

## 29. Adding External Forces: A Generalized F=ma

Return to the equation of robot dynamics:

$$\mathbf M\ddot q+\mathbf C\dot q+g=\tau.$$

Rearrange and premultiply by $\mathbf M^{-1}$:

$$\ddot q+\mathbf M^{-1}\mathbf C\dot q=\mathbf M^{-1}(\tau-g).$$

The left-hand side is precisely the covariant acceleration along the trajectory:

$$\frac{D\dot q}{dt}=\mathbf M^{-1}(\tau-g).$$

Therefore:

$$\boxed{\mathbf M(q)\frac{D\dot q}{dt}=\tau-g}.$$

Compare this with Newton's second law:

$$\boxed{ma=F}.$$

The similarity in their structure is striking!

| Newtonian mechanics | Robot dynamics in configuration space |
|---|---|
| Mass $m$ | Inertial metric $\mathbf M(q)$ |
| Velocity $v$ | Generalized velocity $\dot q$ |
| Acceleration $dv/dt$ | Covariant acceleration $D\dot q/dt$ |
| Force $F$ | Net generalized force $\tau-g$ |
| Straight-line motion at constant velocity | Geodesic motion |

Strictly speaking, a generalized force is a covector, because pairing it with a virtual displacement gives virtual work. Acting as a metric, the mass matrix maps the covariant acceleration, a tangent vector, into its corresponding generalized inertial force, a covector.

This is precisely the operation of lowering an index in differential geometry.

## 30. Generalized Momentum Conservation and Symmetry

The Lagrange equations can also be written as:

$$\dot p_i=\frac{\partial L}{\partial q_i}+Q_i,$$

where:

$$p_i=\frac{\partial L}{\partial\dot q_i}.$$

Suppose a generalized coordinate does not explicitly appear in the Lagrangian, and there is no generalized driving force in that coordinate direction:

$$\frac{\partial L}{\partial q_i}=0,\qquad Q_i=0,$$

Then:

$$\boxed{\dot p_i=0\quad\Longrightarrow\quad p_i=\text{constant}}.$$

This is the conservation of generalized momentum associated with a cyclic coordinate, a direct example of Noether's theorem.

The relationship between symmetries and conservation laws is:

- Spatial translation symmetry corresponds to conservation of momentum;
- Spatial rotation symmetry corresponds to conservation of angular momentum;
- Time translation symmetry corresponds to conservation of energy.

We assume here that the action genuinely possesses the relevant continuous symmetry and that there are no nonconservative external forces that break the conservation law.

For example, in our ideal two-link model, if there is no gravity or other position-dependent potential energy, $q_1$ does not appear in the Lagrangian. If there is no external generalized torque at the hip, then $p_1=M_{11}\dot q_1+M_{12}\dot q_2$ is conserved. Folding the knee changes the mass matrix and can therefore change the hip's angular velocity without changing the total generalized angular momentum.

# Part VIII: Returning to the Real Mechanical System of OpenSprite

## 31. The Floating-Base Mass Matrix

We have so far derived a model with a fixed hip.

For a real humanoid robot such as OpenSprite, however, the pelvis itself can translate and rotate in three-dimensional space. Suppose the robot has $n$ independent joint degrees of freedom. Its generalized velocity can be written as:

$$
\nu=\begin{bmatrix}v_b\\\omega_b\\\dot q_j\end{bmatrix}\in\mathbb R^{n+6}.
$$

The mass matrix can be partitioned into four blocks:

$$
\boxed{\mathbf M(q)=
\begin{bmatrix}
\mathbf M_{bb}&\mathbf M_{bj}\\
\mathbf M_{jb}&\mathbf M_{jj}
\end{bmatrix}}
$$

| Matrix block | Dimensions | Physical meaning |
|---|---|---|
| $\mathbf M_{bb}$ | $6\times6$ | Spatial inertia of the entire robot relative to the base with all joints locked |
| $\mathbf M_{bj}$ | $6\times n$ | Coupling between joint accelerations and generalized inertial forces on the base |
| $\mathbf M_{jb}$ | $n\times6$ | Coupling between base accelerations and generalized inertial forces at the joints |
| $\mathbf M_{jj}$ | $n\times n$ | Inertial coupling among the joints |

This means that when the robot is airborne, suddenly swinging its arms can affect the motion of the pelvis, even though no motor directly actuates the pelvis relative to the world.

This is the inertial coupling between the base and joints.

Floating-base dynamics, expressed using generalized velocities, can generally be written as:

$$
\boxed{\mathbf M(q)\dot\nu+h(q,\nu)=\mathbf S^{\mathsf T}\tau+\mathbf J_c^{\mathsf T}f_c}
$$

Here, $h$ includes the gravity and velocity-dependent rigid-body dynamics terms; $\mathbf S$ is the selection matrix for actuated degrees of freedom; $\mathbf J_c$ maps generalized velocities to contact velocities; and $f_c$ is the corresponding contact force or wrench.

If quaternions are used to represent base orientation, configuration variables and independent generalized velocities have different dimensions, and we generally cannot simply set $\nu=\dot q$. An additional kinematic velocity mapping is needed; the Christoffel formulas derived above in independent coordinate bases cannot be applied unchanged to arbitrary non-coordinate velocity bases.

Nevertheless, the inertia matrix can still be constructed from the total kinetic energy:

$$T=\frac12\nu^{\mathsf T}\mathbf M(q)\nu.$$

As long as the Jacobians use the same definition of generalized velocity, the construction principle remains exactly the same:

$$
\boxed{\mathbf M(q)=\sum_i\left(
m_i\mathbf J_{v_i}^{\mathsf T}\mathbf J_{v_i}
+\mathbf J_{\omega_i}^{\mathsf T}\mathbf I_i\mathbf J_{\omega_i}
\right)}.
$$

For an actual robot model with parallel ankle mechanisms, gear reductions, and rotors, closed-chain constraints, transmission relationships, and reflected inertia must also be handled according to the chosen generalized coordinates. Friction, elasticity, and actuator dynamics must be considered separately depending on the modeling objectives. The derivation above describes the ideal rigid-body inertial system.

## 32. Why Does This Matter for Sim-to-Real Transfer?

Masses, centers of mass, and inertia tensors constitute the inertial parameters specified in a URDF. They determine $\mathbf M(q)$ in configuration space and consequently affect the velocity-dependent terms as well as the gravity term (which is determined by masses and centers of mass).

Therefore, changing the mass distribution of one link can change not only the effective inertia of a particular joint, but also its inertial coupling with other joints and the base.

This also shows that PD gains and mechanical inertia are not unrelated quantities.

For example, near a particular configuration, temporarily neglect coupling and other terms and approximate a single joint as:

$$I_{\mathrm{eff}}\ddot q=K_p(q_d-q)-K_d\dot q,$$

Its small-signal natural frequency and damping ratio are then:

$$\omega_n=\sqrt{\frac{K_p}{I_{\mathrm{eff}}}},
\qquad
\zeta=\frac{K_d}{2\sqrt{K_p I_{\mathrm{eff}}}}.$$

When the leg's configuration changes, so does its effective inertia. The same PD gains may therefore lead to different response characteristics.

This is a local, single-degree-of-freedom approximation and cannot replace a full coupled humanoid model. However, it helps explain a phenomenon we observe when tuning physical robots: the same controller parameters can produce different dynamic behavior in different configurations.

A reinforcement learning policy does not need to solve these analytical equations explicitly in order to learn motion control through interactions with a simulator. However, the trajectories produced in simulation are still governed by its dynamics model. Accurate inertial modeling therefore remains important for sim-to-real transfer.

---

# Conclusion: From Engineering to Mathematics, and Back to Engineering

We can now condense the entire article into a single logical chain.

**Kinematics:**

$$p_i=f_i(q)\quad\Longrightarrow\quad v_i=\mathbf J_{v_i}(q)\dot q.$$

**Rigid-body kinetic energy:**

$$T_i=\frac12m_iv_i^{\mathsf T}v_i+\frac12\omega_i^{\mathsf T}\mathbf I_i\omega_i.$$

**Mapping inertia from rigid-body motion space to joint space:**

$$
\mathbf M(q)=\sum_i\left(
m_i\mathbf J_{v_i}^{\mathsf T}\mathbf J_{v_i}+
\mathbf J_{\omega_i}^{\mathsf T}\mathbf I_i\mathbf J_{\omega_i}\right).
$$

**Action and the calculus of variations:**

$$
\delta\int_{t_0}^{t_1}(T-V)\,dt=0
\quad\Longrightarrow\quad
\frac{d}{dt}\left(\frac{\partial L}{\partial\dot q}\right)-\frac{\partial L}{\partial q}=0.
$$

**Adding nonconservative generalized forces to obtain robot dynamics:**

$$\boxed{\mathbf M(q)\ddot q+\mathbf C(q,\dot q)\dot q+g(q)=\tau}.$$

**Differential geometry:**

$$\boxed{\mathbf M(q)\frac{D\dot q}{dt}=\tau-g}.$$

In the absence of external forces and potential energy, free motion satisfies the geodesic equation of the inertial metric:

$$\boxed{\ddot q^i+\Gamma^i{}_{jk}\dot q^j\dot q^k=0}.$$

Having worked through this material, when we look at the equation of robot dynamics, we should no longer see merely three matrices or vectors to memorize.

$\mathbf M$ is the inertial metric determined by the mass distribution of the entire robot. $\mathbf C\dot q$ is the quadratic velocity term arising from the change of that metric with configuration. $g$ is the gradient of potential energy.

Newtonian mechanics, Lagrangian mechanics, robot dynamics, and differential geometry are not four separate bodies of knowledge.

They are simply different mathematical languages describing the same physical world.
