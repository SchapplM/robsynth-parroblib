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
  * The environment variable `MAPLE_BIN` has to point to the current Maple installation (see README). On Windows, this has to be done through the file MAPLE_BIN.env (see README).

## Contents

The robot models are sorted by the number of legs of the robots and listed in csv tables.
There are functions for adding, reading and filtering robot models.

The following terms are distinguished:

* Basic structure name: denotes the number and kind of the leg chains (but not their orientation)
* Kinematics name: denotes the number and kind of the leg chains and how they are attached to base and platform.
* Actuation name: kinematics name with the suffix "A" and a running number, by which the actuation can be found in a table.

### Functions

The exact arguments and the way the functions work can be taken from their source code and from example calls.
The functions follow those of the database of serial robots in content and naming.

Building the database (e.g. with results of the structural synthesis):
* `parroblib_add_robot`: add a new robot to the database. The robot is characterized by the number and names of the leg chains (from the database of serial robots) and by the actuation

Reading and using the database:
* `parroblib_filter_robots`: output a list of robots by filter criteria (such as number and kind of DoF)
* `parroblib_load_robot.m`: output the properties of a robot
* `parroblib_create_robot_class`: create an instance of a Matlab class for a robot, which then allows further computations with the robot model
* `parroblib_generate_mapleinput`: create the input data for the code generation of this robot
* `parroblib_generate_code`: compute kinematics and dynamics functions symbolically with the HybrDyn toolbox.
* `parroblib_addtopath`: add the Matlab functions of this robot to the Matlab path so that the function calls work.
* `parroblib_create_template_functions.m`: generate Matlab functions from templates. The functions are compilable and faster than the methods implemented in the Matlab class
* `parroblib_update_template_functions.m`: update the template functions to the newest version

Tidying up the database:
* `parroblib_remove_robot`: remove a robot from the database. This is useful for removing robots that later turn out to be unusable, or for adding robots temporarily for testing.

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

#### List of possible actuations for one robot model

The file `sym_aTbR/PxRRRRRRyyyyy/actuation.csv` contains possible actuations of the joints of the robot model's basic structure. Each kinematic structure can have different actuations, each of which results in a different robot.
The table contains the names of the actuated robots, i.e. the name of the kinematics with the suffix A1, A2, ...

#### List of robot parameters for one robot model (models.csv)

The file `sym_aTbR/PxRRRRRRyyyyy/models.csv` contains possible robot parameters for a parameterized robot model. 
The column headings correspond to the individual parameters of the structural and dimensional synthesis.

### Matlab code

Matlab functions for each robot are in the folder `sym_aTbR/PxRRRRRRyyyyy/hd_GuuPvvAzz`.
The dynamics functions with respect to the platform are in the folder A0, for which the actuation of the joints does not matter yet. The folders denoted by an actuation (A1, A2, ...) contain Matlab functions that refer to this one possible actuation.
