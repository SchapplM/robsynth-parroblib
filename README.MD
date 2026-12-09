# Library of parallel robots

This repository contains a collection of models of parallel robots. The models comprise the description of working systems and, in part, symbolically generated kinematics and dynamics of the robots.

Moritz Schappler, moritz.schappler@imes.uni-hannover.de, 2018-12  
(C) Institute of Mechatronic Systems, University of Hannover

## Usage

To use this repository, the path has to be initialized with the script `parroblib_path_init.m` from the root folder.

### Dependencies

The robot models require the following toolboxes, which also have to be downloaded and have their path initialized in Matlab (in this order):
* matlab_toolbox: [GitHub](https://github.com/SchapplM/matlab_toolbox), [LUH internal](https://gitlab.projekt.uni-hannover.de/imes-material/matlab-toolbox)
* robotics-dep-ext: [GitHub](https://github.com/SchapplM/robotics-dep-ext), [LUH internal](https://gitlab.projekt.uni-hannover.de/imes-material/matlab-ext)
* robotics-toolbox: [GitHub](https://github.com/SchapplM/robotics-toolbox), [LUH internal](https://gitlab.projekt.uni-hannover.de/imes-gruppe-robotik/matlab-robotik-toolbox)
* robsynth-serroblib: [GitHub](https://github.com/SchapplM/robsynth-serroblib), [LUH internal](https://gitlab.projekt.uni-hannover.de/imes-gruppe-robotik/serrob_mdlbib)
* robsynth-modelgen: [GitHub](https://github.com/SchapplM/robsynth-modelgen), [LUH internal](https://gitlab.projekt.uni-hannover.de/imes-gruppe-robotik/hybriddyn)
  * Always needed, because some template functions of the leg chains are copied from it. Maple itself is only needed to generate code for new robot models.
  * The environment variable `MAPLE_BIN` has to point to the current Maple installation (see README). On Windows, this has to be done through the file MAPLE_BIN.env (see README).

## Contents

The database contains symmetric parallel robots, i.e. all leg chains of a robot are identical. The robot models are sorted by the DoF of the platform (2T0R, 2T1R, 3T0R, 3T1R, 3T2R, 3T3R) and listed in csv tables.
There are functions for adding, reading and filtering robot models.

The following terms are distinguished:

* Basic structure name: denotes the number and kind of the leg chains (but not their orientation)
* Kinematics name: denotes the number and kind of the leg chains and how they are attached to base and platform.
* Actuation name: kinematics name with the suffix "A" and a running number, by which the actuation can be found in a table.

### Example

The name `P3RRR1G1P1A1` denotes a parallel robot with three leg chains of the type `S3RRR1` from the database of serial robots, base alignment 1, platform alignment 1 and the first possible actuation. An instance of the class `ParRob` of the robotics toolbox is created with the radius of base and platform:

```matlab
RP = parroblib_create_robot_class('P3RRR1G1P1A1', '', 1.0, 0.2);
```

### Functions

The exact arguments and the way the functions work can be taken from their source code and from example calls.
The functions follow those of the database of serial robots in content and naming.

Building the database (e.g. with results of the structural synthesis):
* `parroblib_add_robot`: add a new robot to the database. The robot is characterized by the number and names of the leg chains (from the database of serial robots) and by the actuation

Reading and using the database:
* `parroblib_filter_robots`: output a list of robots by filter criteria (such as number and kind of DoF)
* `parroblib_find_robot`: find a robot model in the csv tables
* `parroblib_load_robot.m`: output the properties of a robot
* `parroblib_create_robot_class`: create an instance of a Matlab class for a robot, which then allows further computations with the robot model
* `parroblib_generate_mapleinput`: create the input data for the code generation of this robot
* `parroblib_generate_code`: compute kinematics and dynamics functions symbolically with the Maple toolbox.
* `parroblib_addtopath`: add the Matlab functions of this robot to the Matlab path so that the function calls work.
* `parroblib_create_template_functions.m`: generate Matlab functions from templates. The functions are compilable and faster than the methods implemented in the Matlab class
* `parroblib_update_template_functions.m`: update the template functions to the newest version
* `parroblib_format_robot_name`: format the name of a robot for publications (Latex)

Tidying up the database:
* `parroblib_remove_robot`: remove a robot from the database. This is useful for removing robots that later turn out to be unusable, or for adding robots temporarily for testing.
* `parroblib_gen_bitarrays`: save the csv tables in Matlab data files, from which the other functions read them. The path initialization only does this if the files do not exist yet. Therefore, run this function after the csv tables have changed, e.g. by a git pull.
* `parroblib_change_properties`: change the properties of the actuations in the database
* Folder `scripts`: scripts for checking and tidying up the database, e.g. for removing isomorphisms

### Overview files

All information of the robot library is stored in csv files (separator: semicolon). This allows automatic processing and version control.

#### List of robot models for one joint sequence

The file `sym_aTbR/sym_aTbR_list.csv` contains a list of all symmetric robot models with a translational and b rotational platform DoF.
The kinematics name of the robot is composed of

* P: denotes parallel robots,
* x: number of legs
* R/P: denotes a revolute or prismatic joint.
* y: running number of the kinematics with this order of revolute and prismatic joints.
* V: marks a variant of the leg-chain kinematics (optional, see SerRobLib)
* zzz: running number of the variant (optional)
* G: marks the orientation of the base coupling joints
* u: its number
* P: marks the orientation of the platform coupling joints
* v: its number

The part RRPRRyyy(Vzzz) of the name corresponds to the systems in the library of serial robots.

The column "Gelenkgruppen" (joint groups) shows which joint axes of a leg chain are parallel to each other: joints with the same number are parallel. This is needed for the name of the robot in publications. A `?` means that it has not been determined yet.

The numbers of the coupling-joint alignments correspond to the methods in `ParRob.align_base_coupling` and `ParRob.align_platform_coupling` of the robotics toolbox. The symbols are those of [Schappler2025_Diss], Tables 3.6 and 3.7:

| Number | Base (G): direction of the joint axes | Symbol | Platform (P): direction of the joint axes | Symbol |
|---|---|---|---|---|
| 1 | vertical | v | vertical | v |
| 2 | tangential | t | tangential | t |
| 3 | radial | r | radial | r |
| 4 | conical | c | pairwise vertical | V |
| 5 | pairwise vertical | V | pairwise tangential | T |
| 6 | pairwise tangential | T | pairwise radial | R |
| 7 | pairwise radial | R | matched to the leg chain (for 3T0R) | m |
| 8 | pairwise conical | C | parallel, in the platform plane (for 3T2R) | p |
| 9 | parallel, in the base plane | p | conical | c |
| 10 | parallel, perpendicular to the base plane | v̄ | tangential and inclined | i |

#### List of possible actuations for one robot model

The file `sym_aTbR/PxRRRRRRyyyyy/actuation.csv` contains possible actuations of the joints of the robot model's basic structure. Each kinematic structure can have different actuations, each of which results in a different robot.
The table contains the names of the actuated robots, i.e. the name of the kinematics with the suffix A1, A2, ...
The column "Rangverlust Plattform-FG" contains the rank loss of the Jacobian. Only actuations with the value 0 move the platform in all intended DoF, and only these are output by `parroblib_filter_robots` by default.

#### List of robot parameters for one robot model (models.csv)

The file `sym_aTbR/PxRRRRRRyyyyy/models.csv` contains possible robot parameters for a parameterized robot model. 
The column headings correspond to the individual parameters of the structural and dimensional synthesis.

#### Folder with results of the structural synthesis

The files `synthesis_result_lists/aTbR.csv` contain the result for all combinations of leg chain, number of legs and coupling joints that have been checked in the structural synthesis, including the ones that do not work. The files ending with `_var` contain the variants of the general leg chains. The column "Status" has the following meaning:

| Status | Meaning |
|---|---|
| 0 | in order, the rank could be checked |
| 1 | excluded because of the number of prismatic joints |
| 2 | excluded by plausibility checks of the DoF of the leg chains |
| 3 | inverse kinematics of single points not solvable |
| 4 | inverse kinematics of the trajectory not solvable |
| 5 | parasitic motion |
| 6 | not checked yet |
| 7 | unhandled case (error) |
| 8 | isomorphism due to a spherical joint as coupling joint |
| 9 | deleted |
| 10 | leg chain is singular |

### Matlab code

Matlab functions for each robot are in the folder `sym_aTbR/PxRRRRRRyyyyy/hd_GuuPvvAzz`.
The dynamics functions with respect to the platform are in the folder A0, for which the actuation of the joints does not matter yet. The folders denoted by an actuation (A1, A2, ...) contain Matlab functions that refer to this one possible actuation.

## Tests

The folder `examples_tests` contains test scripts for the functions of the robot models. The script `number_of_robots_in_database.m` outputs how many robots the database contains.

## References

* [Schappler2025_Diss] Schappler, M.: Combined Structural and Dimensional Synthesis of Task-Specific Parallel-Robot Manipulators: Functional Redundancy and Design Optimization, Dr.-Ing. thesis, Leibniz Universität Hannover (2025), [doi:10.15488/19028](https://doi.org/10.15488/19028)
  * Structural synthesis of parallel robots, Sect. 3.2, the database, Sect. 3.3, and its results, Appendix H
* [Schappler2025_Preprint] Schappler, M.: Structural Synthesis of Parallel Robots via Geometric Permutation of Coupling-Joint Alignments and Leg Chains, preprint (2025), [doi:10.20944/preprints202505.0339.v1](https://doi.org/10.20944/preprints202505.0339.v1)
  * Structural synthesis of parallel robots
* [Schappler2022_ARK3T2R] Schappler, M.: Structural and Dimensional Synthesis of Overconstraint Symmetric 3T2R Parallel Robots using Tait-Bryan-Angle Kinematic Constraints, International Symposium on Advances in Robot Kinematics (2022), [doi:10.1007/978-3-031-08140-8_21](https://doi.org/10.1007/978-3-031-08140-8_21)
  * Parallel robots with five DoF
  * Code: [robotics-paper_ark2022_3T2R](https://github.com/SchapplM/robotics-paper_ark2022_3T2R)
