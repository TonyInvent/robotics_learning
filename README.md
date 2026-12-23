# Robotics Learning

[Open the learning index on GitHub Pages](https://tonyinvent.github.io/robotics_learning/)

How do joint angles determine where a robot's foot lands? How much torque does it take to move the leg? These notes explore kinematics and dynamics through a two-link robot leg with a hip and a knee.

## Four questions about the same leg

| Topic | Given | Find |
| --- | --- | --- |
| Forward kinematics (FK) | Hip and knee angles | Foot position |
| Inverse kinematics (IK) | Target foot position | Joint angles that reach it, if any |
| Forward dynamics (FD) | Joint angles, velocities, and motor torques | Joint accelerations |
| Inverse dynamics (ID) | Joint angles, velocities, and desired accelerations | Required motor torques |

## Robot dynamics from the mass matrix to the principle of least action

| Language | Read on GitHub | Download and open in a browser |
| --- | --- | --- |
| English | [Markdown](Robot_Dynamics_From_Mass_Matrix_to_Variational_Principle_EN.md) | [HTML](Robot_Dynamics_From_Mass_Matrix_to_Variational_Principle_EN.html?raw=1) |
| Chinese | [Markdown](Robot_Dynamics_From_Mass_Matrix_to_Variational_Principle.md) | [HTML](Robot_Dynamics_From_Mass_Matrix_to_Variational_Principle.html?raw=1) |

For a first pass, start with **sections 7–12**. They define the leg geometry and show how each link contributes to the mass matrix. Then read **sections 24–26** to see how gravity and motion affect the motor torques and how to solve the same equation for acceleration.

For the full derivation, **sections 1–6** introduce kinetic energy and Jacobians, **sections 13–23** derive the equations of motion, and **sections 27–32** explore geometry, external forces, and floating-base robots.

## Next topics

- **FK** — Calculate the foot position from the link lengths and joint angles.
- **IK** — Work backward from a target and explore why it can have two solutions, one solution, or none.
