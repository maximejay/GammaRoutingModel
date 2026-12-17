#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Jan 14 17:15:35 2026

@author: maxime
"""

import smash
import gamma_routing_model as gamma
import numpy as np
import scipy
import copy
import os
import datetime

from gamma_routing_model.libfgamma import (
    Mod_Gamma_Routing_Setup,
    Mod_Gamma_Routing_Mesh,
    Mod_Gamma_Routing_Parameters,
    Mod_Gamma_Routing_States,
    Mod_Gamma_Routing_Memory,
    Mod_Gamma_Routing_Results,
    Mod_Gamma_Interface,
)

# ~ GammaRouting is a conceptual flow propagation model
# ~ Copyright 2022, 2023 Hydris-hydrologie, Maxime Jay-Allemand

# ~ This file is part of GammaRouting.

# ~ GammaRouting is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

# ~ GammaRouting is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

# ~ You should have received a copy of the GNU General Public License along with GammaRouting. If not, see <https://www.gnu.org/licenses/>

# ~ Contact: maxime.jay.allemand@hydris-hydrologie.fr


class Routing_Result:
    def __init__(self):
        pass


class SaveGamma:

    def __init__(self, model_gamma):
        self.routing_mesh = model_gamma.routing_mesh
        self.routing_setup = model_gamma.routing_setup
        self.routing_parameters = model_gamma.routing_parameters
        self.routing_results = Routing_Result()

        self.routing_results.discharges = np.zeros(
            shape=(
                len(model_gamma.routing_mesh.gauge_nodes),
                model_gamma.routing_setup.npdt,
            )
        )
        self.routing_results.velocities = np.zeros(
            shape=(
                len(model_gamma.routing_mesh.gauge_nodes),
                model_gamma.routing_setup.npdt,
            )
        )
        for i in range(len(model_gamma.routing_mesh.gauge_nodes)):
            self.routing_results.discharges[i, :] = (
                model_gamma.routing_results.discharges[
                    :, model_gamma.routing_mesh.gauge_nodes[i] - 1
                ]
            )
            self.routing_results.velocities[i, :] = (
                model_gamma.routing_results.velocities[
                    :, model_gamma.routing_mesh.gauge_nodes[i] - 1
                ]
            )


def MatrixCoordsToVectorIndexes(row, col, ncol):
    # Convert Matrix coordinates (row,col) to a vector of indexes
    # if row, col are scalars, it return a scalar
    # if row, col are vector, it return a vector

    return row * ncol + col


def VectorIndexesOfActiveSmashCells(smash_model):
    # Calcul des indexes des pixels actifs du modèle Smash (grille/matrix) et stockage dans un vecteur dont la dimension correspond aux nombres de pixels actifs de Smash
    # Input: un objet modelè smash
    # output: un vecteur contenant les indexes des pixels actifs

    ncol = smash_model.mesh.ncol
    nrow = smash_model.mesh.nrow
    nb_active_cell = np.sum(smash_model.mesh.active_cell)

    index_vector_matrix = np.zeros(nb_active_cell)

    # Index des pixels actifs des matrices Smash stockés dans un vecteur
    k = 0
    for col in range(smash_model.mesh.ncol):

        for row in range(smash_model.mesh.nrow):

            if smash_model.mesh.active_cell[row, col] > 0:

                index_vector_matrix[k] = row * ncol + col
                k = k + 1

    return index_vector_matrix


def VectorIndexesOfSmashGauges(smash_model):
    # Compute the indexes of each smash gauges. Smash gauges coordinates are defined as (row,col) coordinates system
    # Return a vector of the indexes of each gauge computed as row*ncol+col

    ncol = smash_model.mesh.ncol
    nb_active_cell = np.sum(smash_model.mesh.active_cell)
    # index_gauge_pos=smash_model.mesh.gauge_pos[:,0]*(ncol)+smash_model.mesh.gauge_pos[:,1]

    index_gauge_pos = MatrixCoordsToVectorIndexes(
        smash_model.mesh.gauge_pos[:, 0],
        smash_model.mesh.gauge_pos[:, 1],
        ncol,
    )
    index_vector_matrix = VectorIndexesOfActiveSmashCells(smash_model)

    # gauge_pos = np.zeros(nb_active_cell) - 1

    gauge_pos = np.zeros(len(index_gauge_pos))

    for i in range(len(index_gauge_pos)):

        pos = np.where(index_gauge_pos[i] == index_vector_matrix)[0][0]
        gauge_pos[i] = pos

    return gauge_pos


def SmashMesh2DToVector(smash_model):
    # Convert some matrixes of the smash mesh into vectors suitable for the gamma meshing
    # It convert the following matrixes:
    # flwacc : accumulation flow
    # active_cell: the active cells
    # It also build a vector of the indexes of the cells of the smash matrixes: index_vector_matrix[k]=row*ncol+col
    # This function return a dictionary with these 3 vectors

    ncol = smash_model.mesh.ncol
    nrow = smash_model.mesh.nrow
    nb_active_cell = np.sum(smash_model.mesh.active_cell)

    index_vector_matrix = np.zeros(nb_active_cell)
    flw_acc_lin = np.zeros(nb_active_cell)
    active_cell_lin = np.zeros(nb_active_cell)
    dx = np.zeros(nb_active_cell)

    k = 0
    for col in range(smash_model.mesh.ncol):

        for row in range(smash_model.mesh.nrow):

            if smash_model.mesh.active_cell[row, col] > 0:

                index_vector_matrix[k] = row * ncol + col
                flw_acc_lin[k] = smash_model.mesh.flwacc[row, col]
                active_cell_lin[k] = smash_model.mesh.active_cell[row, col]
                dx[k] = smash_model.mesh.dx[row, col]
                k = k + 1

    VectorMesh1D = {
        "MatrixIndexes": index_vector_matrix,
        "FlowAcc": flw_acc_lin,
        "ActivesCells": active_cell_lin,
        "dx": dx,
    }

    return VectorMesh1D


def ComputeNodeLinker(smash_model):
    # This function compute the nodes linker path vector. It return a 2D vector with the corresponding upstream nodes for each node.
    # This mesh is build from a grid mesh where the water flow in 8 possibles directions
    # Return the node linker vector

    nb_upstream_nodes = 8  # number of possible flow directions
    dcol = [0, -1, -1, -1, 0, 1, 1, 1]  # moving directions in column
    drow = [1, 1, 0, -1, -1, -1, 0, 1]  # moving direction in rows
    dkind = [1, 2, 3, 4, 5, 6, 7, 8]  # coding directions

    ncol = smash_model.mesh.ncol
    nrow = smash_model.mesh.nrow
    nb_active_cell = np.sum(smash_model.mesh.active_cell)

    index_vector_matrix = VectorIndexesOfActiveSmashCells(smash_model)

    nodes_linker = np.zeros(shape=(nb_upstream_nodes, nb_active_cell))

    k = 0
    for col in range(smash_model.mesh.ncol):

        for row in range(smash_model.mesh.nrow):

            if smash_model.mesh.active_cell[row, col] > 0:

                l = 0
                for up_nd in range(nb_upstream_nodes):

                    row_imd = int(row + drow[up_nd])
                    col_imd = int(col + dcol[up_nd])

                    if (
                        (col_imd >= 0)
                        and (col_imd < ncol)
                        and (row_imd >= 0)
                        and (row_imd < nrow)
                    ):

                        if (
                            smash_model.mesh.flwdir[row_imd, col_imd]
                            == dkind[up_nd]
                        ):

                            pos_grid = row_imd * (ncol) + col_imd
                            pos_vector = np.where(
                                pos_grid == index_vector_matrix
                            )
                            nodes_linker[l, k] = pos_vector[0][0] + 1
                            l = l + 1

                k = k + 1

    return nodes_linker


def SmashMeshToGammaMesh(smash_model, model_gamma):
    # Build the Gamma mesh from the one of the Smash model.
    # The smash model use a regular grid for the mesh. It is build with python/fortran matrixes
    # Gamma use a custom mesh defined with nodes and reach. It is build with a python/fortran vectors
    # We can convert regular matrixes mesh to vector with this function. We get nodes and reaches with a uniform spatial discretization step.
    # Input:
    # smash_model: the smash model object
    # model_gamma: the  gamma object model to be updated with a new mesh

    nb_nodes = np.sum(smash_model.mesh.active_cell)
    nb_upstream_nodes = 8  # properties of gridded mesh
    model_gamma.routing_mesh_init(
        nb_nodes=nb_nodes, nb_upstream_nodes=nb_upstream_nodes
    )  # initialise the gamma mesh

    VectorMesh1D = SmashMesh2DToVector(smash_model)
    nodes_linker = ComputeNodeLinker(smash_model)
    gauge_pos = VectorIndexesOfSmashGauges(smash_model)

    # Filling the Gamma mesh properties
    model_gamma.routing_mesh.upstream_to_downstream_nodes = (
        np.argsort(VectorMesh1D["FlowAcc"]) + 1
    )
    model_gamma.routing_mesh.nodes_linker = nodes_linker

    model_gamma.routing_mesh_set_control(gauge_pos + 1)

    model_gamma.routing_mesh.surface = (
        VectorMesh1D["dx"] ** 2.0 / 1000.0**2.0
    )  #!km²
    model_gamma.routing_mesh.dx = VectorMesh1D["dx"]

    # Update and finalise the gamma mesh for the model_gamma object
    model_gamma.routing_mesh_update()


def ConfigureGammaWithSmash(smash_model, dt=None, **kwargs):
    # Configure Gamma from the smash model structure
    # Input:
    # smash_model: smash model object
    # dt: time step of the gamma model
    # **kwargs: any arguments for gamma.routing_setup

    if smash_model.setup.routing_module != "zero":
        print(
            "Warnings: you must set smash_model.setup.routing_module to zero"
        )
        smash_model.setup.structure = "zero"

    # initialise the gamma model object
    model_gamma = gamma.Model()

    if "dt" in kwargs:
        kwargs.pop("dt")

    if "npdt" in kwargs:
        kwargs.pop("npdt")
        print("Warnings: npdt cannot set by the user")

    if dt is None:
        dt = smash_model.setup.dt
    else:
        if dt > smash_model.setup.dt:
            print("Warning: Gamma dt cannot be greater than Smash dt")
            dt = smash_model.setup.dt

    npdt = int(smash_model.setup.ntime_step * smash_model.setup.dt / dt)

    # Initialise the gamma model setup
    model_gamma.routing_setup_init(
        npdt=npdt,
        dt=dt,
        dt_data=smash_model.setup.dt,
        npdt_data=smash_model.setup.ntime_step,
        **kwargs,
    )

    # Build the gamma mesh from the smash mesh
    SmashMeshToGammaMesh(smash_model, model_gamma)

    # initialise the parameter of the gamma model
    model_gamma.routing_parameters_init()

    # intialise the states of the gamma model
    model_gamma.routing_states_init()

    # intialise the memory of the gamma model
    model_gamma.routing_memory_init()

    # return the complete gamma model object, ready for run
    return model_gamma


# def GetGammaInflowFromSmash(smash_model, returns_smash_options, dt=None):
#     # Get the current inflow from Smash outflow
#     # Interpolate if dt gamma is lower
#     # return the the matrix 'interpolated_inflows' ready to run the gamma model with gamma.run(interpolated_inflows)

#     if dt is None:
#         dt = smash_model.setup.dt

#     npdt = int(smash_model.setup.ntime_step * smash_model.setup.dt / dt)
#     # nb_nodes = np.sum(smash_model.mesh.active_cell)
#     # ncol = smash_model.mesh.ncol
#     # nrow = smash_model.mesh.nrow

#     # interface inflows
#     # inflows_smash = smash_model.output.qsim_domain.copy()
#     # inflows_smash = smash_model.response.qac.copy()
#     inflows_smash = smash_time_grid_to_time_vector_active_cells(
#         returns_smash_options.q_domain, smash_model
#     )
#     # inflows_domain = np.zeros(shape=(smash_model.setup.ntime_step, nb_nodes))
#     inflows_domain = inflows_smash.transpose()

#     frac_dt = int(smash_model.setup.dt / dt)

#     # interpolation si pdt gamma inférieur
#     if dt < smash_model.setup.dt:
#         # print("desagrégation ...")

#         interpolated_inflows = np.zeros(shape=(npdt, inflows_domain.shape[1]))

#         # Le pdt entre 0 à 1 pour gamma correspond au premier pdt de smash
#         interpolated_inflows[0:frac_dt, :] = inflows_domain[0, :]

#         itg = frac_dt
#         for ts in range(smash_model.setup.ntime_step - 1):

#             tg = ts + 1.0 / frac_dt

#             for itfrac in range(frac_dt):

#                 interpolated_inflows[itg, :] = (
#                     inflows_domain[ts + 1, :] - inflows_domain[ts, :]
#                 ) * (tg - ts) / (ts + 1 - ts) + inflows_domain[ts, :]

#                 itg = itg + 1
#                 tg = tg + 1.0 / frac_dt

#     else:
#         interpolated_inflows = inflows_domain[:, :].copy()

#     return interpolated_inflows


def InterpolatedObservationsAtGauge(smash_model, new_dt=None):
    # Interpolate the observations of the smash model at every gauge for a new time-step

    if new_dt is None:
        new_dt = smash_model.setup.dt

    dt = smash_model.setup.dt

    npdt = int(smash_model.setup._ntime_step * smash_model.setup.dt / dt)
    # interface observations
    observations = smash_model.input_data.qobs.copy()

    # interpolation si pdt gamma inférieur
    if dt < smash_model.setup.dt:

        npdt = int(observations.shape[0] * dt / new_dt)
        interpolated_observations = np.zeros(npdt, observations.shape[0])
        frac_dt = int(dt / new_dt)

        n = int(dt / new_dt)
        T = np.array(list(range(n))) + 1
        med_T = np.median(T)

        k = 0
        l = n
        for ts in range(observations.shape[0]):

            for j in T:
                interpolated_observations[k, :] = observations[ts, :]
                k = k + 1

        # cdl
        interpolated_observations[npdt - frac_dt : npdt, :] = observations[
            observations.shape[0] - 1, :
        ]

    elif new_dt > dt:

        npdt = int(observations.shape[0] * dt / new_dt)
        interpolated_observations = np.zeros(npdt, observations.shape[0])
        frac_dt = int(new_dt / dt)

        n_ts = 0

        for ts in range(npdt):

            interpolated_observations[ts, :] = np.mean(
                observations[n_ts : n_ts + frac_dt, :]
            )
            n_ts = n_ts + frac_dt

    else:

        interpolated_observations = observations[:, :].copy()

        # frac_dt = int(smash_model.setup.dt / dt)
        # interpolated_observations = np.zeros(shape=(npdt, observations.shape[0]))
        # itg = frac_dt

        # # cdt initial
        # interpolated_observations[0:itg, :] = observations[:, 0]

        # for ts in range(smash_model.setup._ntime_step - 1):

        #     tg = ts + 1.0 / frac_dt

        #     for itfrac in range(frac_dt):

        #         interpolated_observations[itg, :] = np.transpose(
        #             (observations[:, ts + 1] - observations[:, ts])
        #             * (tg - ts)
        #             / (ts + 1 - ts)
        #             + observations[:, ts]
        #         )

        #         itg = itg + 1
        #         tg = tg + 1.0 / frac_dt

    # else:
    #     interpolated_observations = observations[:, :].copy()

    return interpolated_observations


def FitDataToNewDt(data, dt, new_dt):
    # interpolate a data vector to a new time step

    if new_dt < dt:

        npdt = int(data.shape[0] * dt / new_dt)
        new_data = np.zeros(npdt)
        frac_dt = int(dt / new_dt)

        n = int(dt / new_dt)
        T = np.array(list(range(n))) + 1
        med_T = np.median(T)

        k = 0
        l = n
        for ts in range(data.shape[0]):

            # with interpolation:
            # if ts == data.shape[0] - 1:
            #     a = 0.0
            # else:
            #     a = (data[ts + 1] - data[ts]) / n

            # a = min(data[ts] / med_T, a)

            # b = data[ts] - a * med_T

            # for j in T:
            #     new_data[k] = a * j + b
            #     k = k + 1

            for j in T:
                new_data[k] = data[ts]
                k = k + 1

        # cdl
        new_data[npdt - frac_dt : npdt] = data[data.shape[0] - 1]

    elif new_dt > dt:

        npdt = int(data.shape[0] * dt / new_dt)
        new_data = np.zeros(npdt)
        frac_dt = int(new_dt / dt)

        n_ts = 0

        for ts in range(npdt):

            new_data[ts] = np.mean(data[n_ts : n_ts + frac_dt])
            n_ts = n_ts + frac_dt

    else:

        new_data = data.copy()

    return new_data


def CopyGammaDischargesToSmashResponse(model_smash, model_gamma):
    # copy q in smash

    for i in range(len(model_gamma.routing_mesh.gauge_nodes)):
        qg = model_gamma.routing_results.discharges[
            :, model_gamma.routing_mesh.gauge_nodes[i] - 1
        ]
        qg_3600 = gamma.smashplug.FitDataToNewDt(
            qg, model_gamma.routing_setup.dt, model_smash.setup.dt
        )

        position_smash = model_gamma.routing_mesh.gauge_name_index[i] - 1

        model_smash.response.q[position_smash, :] = qg_3600


def GammaVectorsToSmashGrid(vector, smash_model):
    # Convert vector from gamma model to smash grid
    # vector[nb_nodes]

    nrow = smash_model.mesh.active_cell.shape[0]
    ncol = smash_model.mesh.active_cell.shape[1]

    grid = np.zeros(shape=(nrow, ncol))

    k = 0
    for col in range(ncol):

        for row in range(nrow):

            if smash_model.mesh.active_cell[row, col] > 0:

                grid[row, col] = vector[k]
                k = k + 1

    return grid


def SmashGridToGammaVectors(grid, smash_model, model_gamma):
    # Convert smash gridded data to vectors for gamma model
    # grid[nbx,nby]

    nrow = smash_model.mesh.active_cell.shape[0]
    ncol = smash_model.mesh.active_cell.shape[1]

    vector = np.zeros(shape=(model_gamma.routing_mesh.nb_nodes))

    k = 0
    for col in range(ncol):

        for row in range(nrow):

            if smash_model.mesh.active_cell[row, col] > 0:

                vector[k] = grid[row, col]
                k = k + 1

    return vector


def smash_grid_to_vector_active_cells(grid, smash_model):

    vector = np.zeros(smash_model.mesh.nac)

    k = 0
    for col in range(smash_model.mesh.ncol):

        for row in range(smash_model.mesh.nrow):

            if smash_model.mesh.active_cell[row, col] > 0:

                vector[k] = grid[row, col]
                k = k + 1

    return vector


def smash_time_grid_to_time_vector_active_cells(grid, smash_model):

    vector = np.zeros(
        shape=(smash_model.mesh.nac, smash_model.setup.ntime_step)
    )

    k = 0
    for col in range(smash_model.mesh.ncol):

        for row in range(smash_model.mesh.nrow):

            if smash_model.mesh.active_cell[row, col] > 0:

                vector[k, :] = grid[row, col, :]
                k = k + 1

    return vector


def SmashDataVectorsToGrid(observations, model_gamma, smash_dt):
    # observations[nb_gauge,npdt]
    # gridded_observation[npdt,nb_cells]

    gridded_observation = (
        np.zeros(
            shape=(
                model_gamma.routing_setup.npdt,
                model_gamma.routing_mesh.nb_nodes,
            )
        )
        - 99.0
    )

    for i in range(len(model_gamma.routing_mesh.gauge_nodes)):

        k = model_gamma.routing_mesh.gauge_nodes[i] - 1
        position_in_smash = model_gamma.routing_mesh.gauge_name_index[i] - 1

        if (k >= 0) and (k <= model_gamma.routing_mesh.nb_nodes):
            # print(f"fitting at obs {pos_observation} for grid {k} from {smash_dt} to {model_gamma.routing_setup.dt}")
            gridded_observation[:, k] = FitDataToNewDt(
                observations[position_in_smash, :],
                smash_dt,
                model_gamma.routing_setup.dt,
            )

    return gridded_observation


def GriddedDataToSmashVectors(gridded_observation, model_gamma, smash_dt):
    # gridded_observation[npdt,nb_cells]
    # observations[nb_gauge,npdt]

    nb_gauge = len(model_gamma.routing_mesh.gauge_nodes)

    observations = np.zeros(
        shape=(
            nb_gauge,
            int(
                gridded_observation.shape[0]
                * model_gamma.routing_setup.dt
                / smash_dt
            ),
        )
    )

    for i in range(len(model_gamma.routing_mesh.gauge_nodes)):

        k = model_gamma.routing_mesh.gauge_nodes[i] - 1
        position_in_smash = model_gamma.routing_mesh.gauge_name_index[i] - 1

        if (k >= 0) and (k <= model_gamma.routing_mesh.nb_nodes):

            observations[position_in_smash, :] = FitDataToNewDt(
                gridded_observation[:, k],
                model_gamma.routing_setup.dt,
                smash_dt,
            )

    return observations


def GetCorrespondingTimeStepRange(smash_model, model_gamma):
    # Get a vector of time-steps of gamma and smash (compare to smash)
    # This is useful for quick ploting
    # Time-Step of Smash is counting from 1 to N
    # Time-Step of Gamma is counting from 1/dt_smash to N+1/dt_smash

    frac_dt = int(smash_model.setup.dt / model_gamma.routing_setup.dt)

    xsmash = np.arange(1, smash_model.setup._ntime_step + 1)
    xgamma = np.arange(
        1 / frac_dt, smash_model.setup._ntime_step + 1 / frac_dt, 1 / frac_dt
    )

    return {"ts_smash": xsmash, "ts_gamma": xgamma}


def normalize_control_vector(control_vector):

    bnd_u = control_vector["boundaries"][:, 1]
    bnd_l = control_vector["boundaries"][:, 0]

    control_vector["X"] = (control_vector["Xt"] - bnd_l) / (bnd_u - bnd_l)

    return control_vector


def unormalize_control_vector(control_vector):

    bnd_u = control_vector["boundaries"][:, 1]
    bnd_l = control_vector["boundaries"][:, 0]

    control_vector["Xt"] = control_vector["X"] * (bnd_u - bnd_l) + bnd_l

    return control_vector


def GetUniformModelParameters(
    smash_model,
    model_gamma,
    control_parameters_list=list(),
    bounds={
        "cp": [0.1, 1000.0],
        "ct": [0.1, 1000.0],
        "hc": [0.3, 5.0],
        "sc": [0.5, 3.0],
    },
):

    # boundaries = gamma.smashplug.get_boundaries(
    #     model_gamma,
    #     smash_model,
    #     control_parameters_list=control_parameters_list,
    #     bounds=bounds,
    # )

    if len(control_parameters_list) == 0:

        control_parameters_list = list()
        control_parameters_list.append(
            smash._constant.STRUCTURE_RR_PARAMETERS[
                smash_model.setup.structure
            ]
        )

        control_parameters_list.append("hc")
        if model_gamma.setup.varying_spread == True:
            control_parameters_list.append("sc")

    else:

        for ctrl_var in control_parameters_list:

            if not (
                ctrl_var in smash_model.rr_parameters.keys
                or ctrl_var in smash_model.rr_initial_states.keys
                or (hasattr(model_gamma.routing_parameters, ctrl_var))
            ):

                print(
                    "Error: Wrong parameter/states in control vector: "
                    + ctrl_var
                )
                return

    boundaries = np.zeros((len(control_parameters_list), 2))

    uniformParameters = np.zeros(len(control_parameters_list))

    for k, ctrl_var in enumerate(control_parameters_list):
        if ctrl_var in smash_model.rr_parameters.keys:

            index_param = list(smash_model.rr_parameters.keys).index(ctrl_var)
            param_smash = smash_model.rr_parameters.values[:, :, index_param]
            mean_param_state = np.mean(
                param_smash, where=(smash_model.mesh.active_cell == 1)
            )

        elif ctrl_var in smash_model.rr_initial_states.keys:

            index_state = list(smash_model.rr_initial_states).keys.index(
                ctrl_var
            )
            states_smash = smash_model.rr_initial_states.values[
                :, :, index_state
            ]
            mean_param_state = np.mean(
                states_smash, where=(smash_model.mesh.active_cell == 1)
            )

        elif hasattr(model_gamma.routing_parameters, ctrl_var):

            if ctrl_var == "hc":

                mean_param_state = np.mean(
                    model_gamma.routing_parameters.hc[:]
                )

            if ctrl_var == "sc":

                mean_param_state = np.mean(
                    model_gamma.routing_parameters.sc[:]
                )

        else:
            print(
                "Error: Wrong parameter/states in control vector: " + ctrl_var
            )
            return

        uniformParameters[k] = mean_param_state

        boundaries[k, 0] = bounds[ctrl_var][0]
        boundaries[k, 1] = bounds[ctrl_var][1]

    control_vector = {
        "X": uniformParameters,
        "Xt": uniformParameters,
        "ParamList": control_parameters_list,
        "NbNodes": None,
        "boundaries": boundaries,
        "bounds": bounds,
        "mapping": "uniform",
        "iteration": 0,
    }

    return control_vector


def VectorizeModelParameters(
    smash_model,
    model_gamma,
    control_parameters_list=list(),
    bounds={
        "cp": [0.1, 1000.0],
        "ct": [0.1, 1000.0],
        "hc": [0.3, 5.0],
        "sc": [0.5, 3.0],
    },
):
    # Get all controlled parameters from Smash and Gamma and vectorize them
    # Return a the control vector dictionary with component:
    #'X' : the control vector
    #'ParamList' : the list of controled parameter
    #'NbNodes' : the number of active cells/nodes for each controlloed parameter
    # X has the following order:
    # - Gradient of Smash in the order of the control_vector
    # - Gradient of Gamma : 1st hc, 2nd sc
    boundaries = gamma.smashplug.get_boundaries(
        model_gamma,
        smash_model,
        control_parameters_list=control_parameters_list,
        bounds=bounds,
    )

    if len(control_parameters_list) == 0:

        control_parameters_list = list()
        control_parameters_list.append(
            smash._constant.STRUCTURE_RR_PARAMETERS[
                smash_model.setup.structure
            ]
        )

        control_parameters_list.append("hc")
        if model_gamma.setup.varying_spread == True:
            control_parameters_list.append("sc")

    else:

        for ctrl_var in control_parameters_list:

            if not (
                ctrl_var in smash_model.rr_parameters.keys
                or ctrl_var in smash_model.rr_initial_states.keys
                or (hasattr(model_gamma.routing_parameters, ctrl_var))
            ):

                print(
                    "Error: Wrong parameter/states in control vector: "
                    + ctrl_var
                )
                return

    SizeOfControl = len(control_parameters_list)
    LinearizedParameters = np.zeros(
        SizeOfControl * model_gamma.routing_mesh.nb_nodes
    )

    k = 0  # indexe of the current cell

    for ctrl_var in control_parameters_list:

        if ctrl_var in smash_model.rr_parameters.keys:

            index_param = list(smash_model.rr_parameters.keys).index(ctrl_var)
            param_smash = smash_model.rr_parameters.values[:, :, index_param]

            for col in range(smash_model.mesh.ncol):

                for row in range(smash_model.mesh.nrow):

                    if smash_model.mesh.active_cell[row, col] > 0:

                        LinearizedParameters[k] = param_smash[row, col]
                        k = k + 1

        if ctrl_var in smash_model.rr_initial_states.keys:

            index_state = list(smash_model.rr_initial_states).keys.index(
                ctrl_var
            )
            states_smash = smash_model.rr_initial_states.values[
                :, :, index_state
            ]

            for col in range(smash_model.mesh.ncol):

                for row in range(smash_model.mesh.nrow):

                    if smash_model.mesh.active_cell[row, col] > 0:

                        LinearizedParameters[k] = states_smash[row, col]
                        k = k + 1

    nb_nodes = model_gamma.routing_mesh.nb_nodes

    for ctrl_var in control_parameters_list:

        if hasattr(model_gamma.routing_parameters, ctrl_var):

            if ctrl_var == "hc":

                LinearizedParameters[k : k + nb_nodes] = (
                    model_gamma.routing_parameters.hc[:]
                )
                k = k + nb_nodes

            if ctrl_var == "sc":

                LinearizedParameters[k : k + nb_nodes] = (
                    model_gamma.routing_parameters.sc[:]
                )
                k = k + nb_nodes

    control_vector = {
        "X": None,
        "Xt": LinearizedParameters,
        "ParamList": control_parameters_list,
        "NbNodes": nb_nodes,
        "boundaries": boundaries,
        "bounds": bounds,
        "mapping": "distributed",
        "iteration": 0,
    }

    return control_vector


def SetUniformModelParameters(control_vector, smash_model, model_gamma):

    for k, ctrl_var in enumerate(control_vector["ParamList"]):

        if ctrl_var in smash_model.rr_parameters.keys:
            smash_model.set_rr_parameters(ctrl_var, control_vector["X"][k])

        elif ctrl_var in smash_model.rr_initial_states.keys:
            smash_model.set_rr_initial_states(ctrl_var, control_vector["X"][k])

        elif hasattr(model_gamma.routing_parameters, ctrl_var):
            if ctrl_var == "hc":
                model_gamma.routing_parameters_change(
                    hc=control_vector["X"][k]
                )

            if ctrl_var == "sc":
                model_gamma.routing_parameters_change(
                    sc=control_vector["X"][k]
                )

        else:
            print(f"Error, wrong parameters name {ctrl_var}")


def SetVectorizedModelParameters(control_vector, smash_model, model_gamma):
    # Update the smash model object and the gamma model object from the control_vector dictionary
    # control_vector['X'] has the following order:
    # - Gradient of Smash in the order of the control_vector["ParamList"]
    # - Gradient of Gamma : 1st hc, 2nd sc

    control_vector = unormalize_control_vector(control_vector)

    if not (
        ("X" in control_vector)
        and ("Xt" in control_vector)
        and ("ParamList" in control_vector)
        and ("NbNodes" in control_vector)
    ):
        print(
            "Error: the control vector is an incomplete dictionary. You must provide a control vector build with the function VectorizeModelParameters"
        )
        raise ValueError(
            "Error: the control vector is an incomplete dictionary. You must provide a control vector build with the function VectorizeModelParameters"
        )

    k = 0

    # corresponding smash function : smash/core/simulation/_optimize/_x_to_parameters_states
    for ctrl_var in control_vector["ParamList"]:

        if ctrl_var in smash_model.rr_parameters.keys:

            MatrixParameters = smash_model.get_rr_parameters(ctrl_var)

            for col in range(smash_model.mesh.ncol):

                for row in range(smash_model.mesh.nrow):

                    if smash_model.mesh.active_cell[row, col] > 0:

                        MatrixParameters[row, col] = control_vector["Xt"][k]

                        k = k + 1

            smash_model.set_rr_parameters(ctrl_var, MatrixParameters)

        if ctrl_var in smash_model.rr_initial_states.keys:

            MatrixStates = smash_model.get_rr_initial_states(ctrl_var)

            for col in range(smash_model.mesh.ncol):

                for row in range(smash_model.mesh.nrow):

                    if smash_model.mesh.active_cell[row, col] > 0:

                        MatrixStates[row, col] = control_vector["Xt"][k]

                        k = k + 1

            smash_model.set_rr_initial_states(ctrl_var, MatrixStates)

    # Update for Gamma only
    nb_nodes = control_vector["NbNodes"]

    for ctrl_var in control_vector["ParamList"]:

        if hasattr(model_gamma.routing_parameters, ctrl_var):

            if ctrl_var == "hc":

                if model_gamma.routing_setup.hydraulics_coef_uniform == 1:
                    model_gamma.routing_parameters_change(
                        hc=control_vector["Xt"][k]
                    )
                else:
                    model_gamma.routing_parameters_change(
                        hc=control_vector["Xt"][k : k + nb_nodes]
                    )

                k = k + nb_nodes

            if ctrl_var == "sc":

                if model_gamma.routing_setup.spreading_uniform == 1:
                    model_gamma.routing_parameters_change(
                        sc=control_vector["Xt"][k]
                    )
                else:
                    model_gamma.routing_parameters_change(
                        sc=control_vector["Xt"][k : k + nb_nodes]
                    )

                k = k + nb_nodes


def ComputeModelGradients(
    control_vector,
    smash_model,
    model_gamma,
    interpolated_inflows,
    observations,
    set_param=False,
):
    # Compute the Gradients dCost/dX for model M(X)=M(Xgamma,Xsmash)
    # That computation required:
    # 1)dCost/dXgamma
    # 2)dCost/dYsmash
    # 3)dYsmash/dXsmash
    # This function return a single vector with all aggregated gradient in the following order:
    # - Gradient of Smash in the order of the control_vector
    # - Gradient of Gamma : 1st hc, 2nd sc

    inflows_f32 = np.array(interpolated_inflows, order="F", dtype="float32")
    observations_f32 = np.array(observations, order="F", dtype="float32")

    # Gradients of COST with respect to routing_parameters
    Grad_dCOST_dROUTINGPARAMETERS = np.zeros(
        shape=(2, model_gamma.routing_mesh.nb_nodes),
        order="F",
        dtype="float32",
    )

    print("call routing_gamma_forward_adjoint_b")
    gamma.libfgamma.Mod_Gamma_Interface.routing_gamma_forward_adjoint_b(
        model_gamma.routing_setup,
        model_gamma.routing_mesh,
        model_gamma.routing_parameters,
        inflows_f32,
        observations_f32,
        model_gamma.routing_states,
        model_gamma.routing_memory,
        model_gamma.routing_results,
        Grad_dCOST_dROUTINGPARAMETERS,
    )

    # Gradients of COST with respect to inflows (inflows_f32)
    Grad_dCOST_dINFLOWS = np.zeros(
        shape=(
            model_gamma.routing_setup.npdt_inflows,
            model_gamma.routing_mesh.nb_nodes,
        ),
        order="F",
        dtype="float32",
    )

    print("call routing_gamma_forward_adjoint_b0")
    gamma.libfgamma.Mod_Gamma_Interface.routing_gamma_forward_adjoint_b0(
        model_gamma.routing_setup,
        model_gamma.routing_mesh,
        model_gamma.routing_parameters,
        inflows_f32,
        observations_f32,
        model_gamma.routing_states,
        model_gamma.routing_memory,
        model_gamma.routing_results,
        Grad_dCOST_dINFLOWS,
    )

    control_smash = copy.deepcopy(control_vector)
    param_gamma = ["hc", "sc"]

    for key, value in control_vector.items():
        for p in param_gamma:

            if key in param_gamma:
                del control_smash["key"]

            if isinstance(value, (list, tuple)):
                if p in value:
                    control_smash[key].remove(p)

            if isinstance(value, dict):
                if p in value.keys():
                    del control_smash[key][p]

    print("call smash_model.backward_run")
    return_smash = smash_model.backward_run(
        mapping="distributed",
        diff_target="q",
        return_options={"grad": True},
        optimize_options={
            "parameters": control_smash["ParamList"],
            "bounds": control_smash["bounds"],
        },
        cotangent=Grad_dCOST_dINFLOWS.transpose(),
    )

    SmashGradients = return_smash.grad

    nb_param_smash = len(control_smash["ParamList"])

    LinearizedGradientsForSmash = np.zeros(
        model_gamma.routing_mesh.nb_nodes * nb_param_smash
    )
    nbnode = model_gamma.routing_mesh.nb_nodes

    for i in range(nb_param_smash):
        LinearizedGradientsForSmash[i * nbnode : nbnode + i * nbnode] = (
            SmashGradients[i * nbnode : nbnode + i * nbnode]
        )

    print("""\nOriginal projected gradients:\n-----------------------------""")
    print(
        "hc:",
        np.sqrt(np.sum(Grad_dCOST_dROUTINGPARAMETERS[0, :] ** 2.0)),
    )
    print(
        "sc:",
        np.sqrt(np.sum(Grad_dCOST_dROUTINGPARAMETERS[1, :] ** 2.0)),
    )

    for i in range(nb_param_smash):
        print(
            f"{control_smash['ParamList'][i]}:",
            np.sqrt(
                np.sum(
                    LinearizedGradientsForSmash[
                        i * nbnode : nbnode + i * nbnode
                    ]
                    ** 2.0
                )
            ),
        )

    # Finally we aggregate all computed gradients in a single vector given the control_vector
    NbControledGammaParameter = 0
    if "hc" in control_vector["ParamList"]:
        NbControledGammaParameter = NbControledGammaParameter + 1

    if "sc" in control_vector["ParamList"]:
        NbControledGammaParameter = NbControledGammaParameter + 1

    OutputsGradients = np.zeros(
        len(LinearizedGradientsForSmash)
        + NbControledGammaParameter * control_vector["NbNodes"]
    )

    OutputsGradients[0 : len(LinearizedGradientsForSmash)] = (
        LinearizedGradientsForSmash
    )
    position = len(LinearizedGradientsForSmash)

    for ctrl_var in control_vector["ParamList"]:

        if hasattr(model_gamma.routing_parameters, ctrl_var):

            if ctrl_var == "hc":

                if model_gamma.routing_setup.hydraulics_coef_uniform == 1:
                    OutputsGradients[
                        position : position + control_vector["NbNodes"]
                    ] = Grad_dCOST_dROUTINGPARAMETERS[0, :] / float(
                        control_vector["NbNodes"]
                    )
                else:
                    OutputsGradients[
                        position : position + control_vector["NbNodes"]
                    ] = Grad_dCOST_dROUTINGPARAMETERS[0, :]

                position = position + control_vector["NbNodes"]

            if ctrl_var == "sc":

                if model_gamma.routing_setup.spreading_uniform == 1:
                    OutputsGradients[
                        position : position + control_vector["NbNodes"]
                    ] = Grad_dCOST_dROUTINGPARAMETERS[1, :] / float(
                        control_vector["NbNodes"]
                    )
                else:
                    OutputsGradients[
                        position : position + control_vector["NbNodes"]
                    ] = Grad_dCOST_dROUTINGPARAMETERS[1, :]

                position = position + control_vector["NbNodes"]

    return np.array(OutputsGradients, dtype="float64")


def RunCoupledModel(smash_model, model_gamma, routing_memory_init=False):
    # Run the direct problem of the coupled model Smash and Gamma

    print("</> Run of the Smash model")
    ret = smash_model.forward_run(return_options={"q_domain": True})

    inflows_smash = smash_time_grid_to_time_vector_active_cells(
        ret.q_domain, smash_model
    )
    inflows_domain = inflows_smash.transpose()

    # run the model
    print("</> Run the Gamma Routing model")
    model_gamma.run(
        inflows_domain,
        states_init=False,
        routing_memory_init=routing_memory_init,
    )

    print("</> Copy the simulated discharges in the smash model object")
    gamma.smashplug.CopyGammaDischargesToSmashResponse(
        smash_model, model_gamma
    )


def ComputeCost(
    X,
    control_vector,
    smash_model,
    model_gamma,
    observations,
):
    # Compute the gamma cost function and the gradients of dCost/(dXsmash,dXgamma)

    # Get the new control vector
    print("\nUpdating the control vector")
    control_vector["X"] = X

    # Set the new control vector to the Smash and Gamma Model => unormalize parameters
    if control_vector["mapping"] == "distributed":
        SetVectorizedModelParameters(control_vector, smash_model, model_gamma)
    elif control_vector["mapping"] == "uniform":
        SetUniformModelParameters(control_vector, smash_model, model_gamma)

    print("Run the smash model")  # => will normalize param inside the model
    return_var = smash_model.forward_run(return_options={"q_domain": True})

    print("Get inflows from Smash")
    inflows = smash_time_grid_to_time_vector_active_cells(
        return_var.q_domain, smash_model
    )
    inflows_transpose = inflows.transpose()

    # run the model
    print("Run the Gamma model")
    model_gamma.run(
        inflows_transpose, states_init=False, routing_memory_init=False
    )

    print("Compute the cost")
    model_gamma.cost_function(
        observations, model_gamma.routing_results.discharges
    )
    cost = model_gamma.routing_results.costs[0]

    print("-------------------------------------------------------------")
    print(
        f"Cost={model_gamma.routing_results.costs[0]} | J0={model_gamma.routing_results.costs[1]} | Jreg={model_gamma.routing_setup.ponderation_regul*model_gamma.routing_results.costs[2]}"
    )
    print("-------------------------------------------------------------")

    if not os.path.exists("minimisation_cost.txt"):
        with open("minimisation_cost.txt", "a") as f:
            f.write("Iter Catchment J J0 Jreg\n")

    with open("minimisation_cost.txt", "a") as f:
        f.write(
            f"{control_vector['iteration']} "
            + smash_model.mesh.code[0]
            + f" {model_gamma.routing_results.costs[0]}  {model_gamma.routing_results.costs[1]}  {model_gamma.routing_setup.ponderation_regul*model_gamma.routing_results.costs[2]}"
            "\n"
        )

    # Store cost during the minimization
    if "cost" in control_vector:
        control_vector["cost"] = np.concatenate(
            (
                control_vector["cost"],
                np.array(
                    [
                        control_vector["cost"][-1, 0] + 1,
                        model_gamma.routing_results.costs[0],
                        model_gamma.routing_results.costs[1],
                        model_gamma.routing_results.costs[2],
                    ],
                    ndmin=2,
                ),
            ),
            axis=0,
        )
    else:
        control_vector["cost"] = np.array(
            [
                0,
                model_gamma.routing_results.costs[0],
                model_gamma.routing_results.costs[1],
                model_gamma.routing_results.costs[2],
            ],
            ndmin=2,
        )

    control_vector["iteration"] = control_vector["iteration"] + 1

    return cost


def ComputeCostAndGradients(
    X,
    control_vector,
    smash_model,
    model_gamma,
    observations,
):
    # Compute the gamma cost function and the gradients of dCost/(dXsmash,dXgamma)

    # Get the new control vector
    print("\nUpdating the control vector")
    control_vector["X"] = X

    # Set the new control vector to the Smash and Gamma Model => unormalize parameters
    SetVectorizedModelParameters(control_vector, smash_model, model_gamma)

    print("Run the smash model")  # => will normalize param inside the model
    return_var = smash_model.forward_run(return_options={"q_domain": True})

    print("Get inflows from Smash")
    inflows = smash_time_grid_to_time_vector_active_cells(
        return_var.q_domain, smash_model
    )
    inflows_transpose = inflows.transpose()

    # run the model
    print("Run the Gamma model")
    model_gamma.run(
        inflows_transpose, states_init=False, routing_memory_init=False
    )

    print("Compute the cost")
    model_gamma.cost_function(
        observations, model_gamma.routing_results.discharges
    )
    cost = model_gamma.routing_results.costs[0]

    print("-------------------------------------------------------------")
    print(
        f"Cost={model_gamma.routing_results.costs[0]} | J0={model_gamma.routing_results.costs[1]} | Jreg={model_gamma.routing_setup.ponderation_regul*model_gamma.routing_results.costs[2]}"
    )
    print("-------------------------------------------------------------")

    if not os.path.exists("minimisation_cost.txt"):
        with open("minimisation_cost.txt", "a") as f:
            f.write("Iter Catchment J J0 Jreg\n")

    with open("minimisation_cost.txt", "a") as f:
        f.write(
            f"{control_vector['iteration']} "
            + smash_model.mesh.code[0]
            + f" {model_gamma.routing_results.costs[0]}  {model_gamma.routing_results.costs[1]}  {model_gamma.routing_setup.ponderation_regul*model_gamma.routing_results.costs[2]}"
            "\n"
        )

    # Store cost during the minimization
    if "cost" in control_vector:
        control_vector["cost"] = np.concatenate(
            (
                control_vector["cost"],
                np.array(
                    [
                        control_vector["cost"][-1, 0] + 1,
                        model_gamma.routing_results.costs[0],
                        model_gamma.routing_results.costs[1],
                        model_gamma.routing_results.costs[2],
                    ],
                    ndmin=2,
                ),
            ),
            axis=0,
        )
    else:
        control_vector["cost"] = np.array(
            [
                0,
                model_gamma.routing_results.costs[0],
                model_gamma.routing_results.costs[1],
                model_gamma.routing_results.costs[2],
            ],
            ndmin=2,
        )

    gradient = ComputeModelGradients(
        control_vector,
        smash_model,
        model_gamma,
        inflows_transpose,
        observations,
    )

    control_vector["iteration"] = control_vector["iteration"] + 1

    return cost, gradient


def get_boundaries(
    model_gamma,
    model_smash,
    control_parameters_list=["cp", "hc", "sc"],
    bounds={
        "cp": [0.1, 1000.0],
        "hc": [0.5, 10],
        "sc": [1.0, 3.0],
    },
):

    nnodes = model_gamma.routing_mesh.nb_nodes
    ncontrol = len(control_parameters_list) * model_gamma.routing_mesh.nb_nodes
    boundaries = np.zeros(shape=(ncontrol, 2))

    # define the boundaris
    if len(control_parameters_list) != len(bounds):
        raise ValueError(
            "Error: The number of boundaries is different than the number of controls"
        )

    position = 0
    for control in control_parameters_list:

        # set only smash boundaries first
        if control in model_smash.rr_parameters.keys:

            if not control in bounds:
                raise ValueError(
                    f"Error: The controlled variable {control} is not in the boundaries definition"
                )

            boundaries[position : position + nnodes, 0] = bounds[control][0]
            boundaries[position : position + nnodes, 1] = bounds[control][1]
            position = position + nnodes

        if control in model_smash.rr_initial_states.keys:

            if not control in bounds:
                raise ValueError(
                    f"Error: The controlled variable {control} is not in the boundaries definition"
                )

            boundaries[position : position + nnodes, 0] = bounds[control][0]
            boundaries[position : position + nnodes, 1] = bounds[control][1]
            position = position + nnodes

    for control in control_parameters_list:

        # set only gamma boundaries
        if hasattr(model_gamma.routing_parameters, control):

            if control == "hc":

                if not "hc" in bounds:
                    raise ValueError(
                        f"Error: The controlled variable hc is not in the boundaries definition"
                    )

                boundaries[position : position + nnodes, 0] = bounds["hc"][0]
                boundaries[position : position + nnodes, 1] = bounds["hc"][1]

                model_gamma.routing_parameters.hc = (
                    model_gamma.routing_parameters.hc
                )

                position = position + nnodes

            if control == "sc":

                if not "sc" in bounds:
                    raise ValueError(
                        f"Error: The controlled variable sc is not in the boundaries definition"
                    )

                boundaries[position : position + nnodes, 0] = bounds["sc"][0]
                boundaries[position : position + nnodes, 1] = bounds["sc"][1]

                model_gamma.routing_parameters.sc = (
                    model_gamma.routing_parameters.sc
                )

                position = position + nnodes

    return boundaries


def OptimizeCoupledModel(
    smash_model,
    model_gamma,
    observations=None,
    control_parameters_list=["cp", "hc", "sc"],
    bounds={
        "cp": [0.1, 1000.0],
        "hc": [0.5, 10],
        "sc": [1.0, 3.0],
    },
    maxiter=10,
    maxfun=20,
    tol=None,
    inplace=False,
    mapping="distributed",
    optim_type="local",
    local_optimizer="L-BFGS-B",
):

    # Optimize the distributed parameters of the coupled model using the lbfgsb controler

    optimized_gamma = model_gamma.copy()
    optimized_smash = smash_model.copy()

    # set bounds to Gamma model
    for key, bnd in bounds.items():
        if key == "hc":
            optimized_gamma.boundaries_change(hc_bnd=bounds["hc"])
        if key == "sc":
            optimized_gamma.boundaries_change(sc_bnd=bounds["sc"])

    if observations is None:
        observations = gamma.smashplug.SmashDataVectorsToGrid(
            smash_model.response_data.q,
            model_gamma,
            smash_dt=smash_model.setup.dt,
        )

    if observations.shape != optimized_gamma.routing_results.discharges.shape:
        raise ValueError(
            f"Observations vectors has not the same shape ({observations.shape}) than the outputs discharges of Gamma ({optimized_gamma.routing_results.discharges.shape})"
        )

    if mapping == "uniform":

        ControlVector = gamma.smashplug.GetUniformModelParameters(
            smash_model,
            model_gamma,
            control_parameters_list=control_parameters_list,
            bounds=bounds,
        )

    else:
        # define the new control vector with scaled parameters
        ControlVector = gamma.smashplug.VectorizeModelParameters(
            optimized_smash,
            optimized_gamma,
            control_parameters_list=control_parameters_list,
            bounds=bounds,
        )

        ControlVector = normalize_control_vector(ControlVector)

        bounds = np.zeros(shape=ControlVector["boundaries"].shape)
        bounds[:, 0] = 0.0
        bounds[:, 1] = 1.0

    if mapping == "distributed" and optim_type == "local":

        res = scipy.optimize.minimize(
            gamma.smashplug.ComputeCostAndGradients,
            ControlVector["X"],
            args=(
                ControlVector,
                optimized_smash,
                optimized_gamma,
                observations,
            ),
            method=local_optimizer,
            jac=True,
            bounds=bounds,
            tol=tol,
            options={
                "disp": True,
                "maxiter": maxiter,
                "verbose": 1,
                "maxfun": maxfun,
            },
        )

    elif mapping == "distributed" and optim_type == "global":

        res = scipy.optimize.shgo(
            gamma.smashplug.ComputeCostAndGradients,
            args=(
                ControlVector,
                optimized_smash,
                optimized_gamma,
                observations,
            ),
            n=10,
            options={
                "local_iter": 3,
                "maxiter": 5,
                "jac": True,
            },
            bounds=bounds,
            minimizer_kwargs={"method": "L-BFGS-B", "tol": tol},
            sampling_method="simplicial",  # "halton | sobol | simplicial"
        )

    elif mapping == "uniform":

        res = scipy.optimize.minimize(
            gamma.smashplug.ComputeCost,
            ControlVector["X"],
            args=(
                ControlVector,
                optimized_smash,
                optimized_gamma,
                observations,
            ),
            method="Nelder-Mead",
            bounds=ControlVector["boundaries"],
            options={
                "disp": True,
                "maxiter": maxiter,
            },
        )

    ControlVector["scipy_res"] = res

    # get results
    new_parameters = res.x
    # set the optimal parameter to the Smash and Gamma Model
    ControlVector["X"] = new_parameters

    if mapping == "uniform":
        gamma.smashplug.SetUniformModelParameters(
            ControlVector, optimized_smash, optimized_gamma
        )
    else:
        gamma.smashplug.SetVectorizedModelParameters(
            ControlVector, optimized_smash, optimized_gamma
        )

    # Run the direct coupled model Gamma o Smash-
    gamma.smashplug.RunCoupledModel(optimized_smash, optimized_gamma)

    if inplace == True:
        model_gamma = optimized_gamma.copy()
        smash_model = optimized_smash.copy()
        return ControlVector

    if inplace == False:
        return (ControlVector, optimized_smash, optimized_gamma)


def calibration_parameters_smash(
    model_smash_bck,
    model_gamma_bck,
    observations,
    bounds,
    states_init=True,
    routing_memory_init=False,
):

    model_smash = model_smash_bck.copy()
    model_gamma = model_gamma_bck.copy()

    pos_cp = np.where(model_smash.rr_parameters.keys == "cp")
    pos_ct = np.where(model_smash.rr_parameters.keys == "ct")
    X = np.concatenate(
        (
            (
                model_smash.rr_parameters.values[:, :, pos_cp[0][0]].flatten()
                - bounds["cp"][0]
            )
            / (bounds["cp"][1] - bounds["cp"][0]),
            (
                model_smash.rr_parameters.values[:, :, pos_ct[0][0]].flatten()
                - bounds["ct"][0]
            )
            / (bounds["ct"][1] - bounds["ct"][0]),
        ),
        axis=0,
    )
    # first initialise states
    # initialise states
    if states_init:
        model_gamma.routing_states_init()

    if routing_memory_init:
        model_gamma.routing_memory_init()

    try:
        _ = model_gamma.routing_memory.states[0]
    except ValueError as e:
        if "array is NULL" in str(e):
            model_gamma.routing_memory_init()

    # initialise routing_results
    model_gamma.routing_results_init()

    normalized_bounds = np.zeros(shape=(X.size, 2))
    normalized_bounds[:, 0] = 0.0
    normalized_bounds[:, 1] = 1.0

    res = scipy.optimize.minimize(
        run_backward_djdx,
        X,
        args=(model_smash, model_gamma, observations, bounds),
        method="L-BFGS-B",  # "L-BFGS-B", SLSQP
        jac=True,
        bounds=normalized_bounds,
        options={
            "disp": True,
            "maxiter": 50,
            "verbose": 1,
            "maxfun": 100,
        },
    )

    return_var = model_smash.forward_run(
        return_options={"q_domain": True, "q_domain_kind_qt": True}
    )

    inflows = smash_time_grid_to_time_vector_active_cells(
        return_var.q_domain, model_smash
    )
    model_gamma.run(
        inflows.transpose(), states_init=False, routing_memory_init=False
    )

    return res, model_smash, model_gamma


def run_backward_djdx(X, model_smash, model_gamma, observations, bounds):

    pos_cp = np.where(model_smash.rr_parameters.keys == "cp")
    pos_ct = np.where(model_smash.rr_parameters.keys == "ct")
    shape_param = model_smash.rr_parameters.values.shape
    newX = np.reshape(X, shape=(shape_param[0], 2, shape_param[1]))

    model_smash.rr_parameters.values[:, :, pos_cp[0][0]] = (
        newX[:, 0, :] * (bounds["cp"][1] - bounds["cp"][0]) + bounds["cp"][0]
    )
    model_smash.rr_parameters.values[:, :, pos_ct[0][0]] = (
        newX[:, 1, :] * (bounds["ct"][1] - bounds["ct"][0]) + bounds["ct"][0]
    )

    return_var = model_smash.forward_run(
        return_options={"q_domain": True, "q_domain_kind_qt": True}
    )

    inflows = smash_time_grid_to_time_vector_active_cells(
        return_var.q_domain, model_smash
    )
    model_gamma.run(
        inflows.transpose(), states_init=False, routing_memory_init=False
    )

    model_gamma.cost_function(
        observations, model_gamma.routing_results.discharges
    )
    # cost = np.float32()
    cost = model_gamma.routing_results.costs[0]

    inflows_trans = np.array(inflows.transpose(), order="F", dtype="float32")
    observations = np.array(observations, order="F", dtype="float32")

    # Gradients of COST with respect to qt
    gamma_gradients = np.zeros(
        shape=(
            model_gamma.routing_setup.npdt_inflows,
            model_gamma.routing_mesh.nb_nodes,
        ),
        order="F",
        dtype="float32",
    )

    Mod_Gamma_Interface.routing_gamma_forward_adjoint_b0(
        model_gamma.routing_setup,
        model_gamma.routing_mesh,
        model_gamma.routing_parameters,
        inflows_trans,
        observations,
        model_gamma.routing_states,
        model_gamma.routing_memory,
        model_gamma.routing_results,
        gamma_gradients,
    )

    # int_gamma_gradient = np.mean(np.array(gamma_gradients, dtype="float64"), axis=0)

    # SmashGradients = model_smash.backward_run(
    #     mapping="distributed",
    #     grad_mode="q",
    #     optimize_options={
    #         "parameters": ["cp", "ct"],
    #         "bounds": bounds,
    #     },
    #     input_derivatives=gamma_gradients.transpose(),
    # )
    return_smash = model_smash.backward_run(
        mapping="distributed",
        diff_target="q",
        return_options={"grad": True},
        optimize_options={
            "parameters": ["cp", "ct"],
            "bounds": bounds,
        },
        cotangent=gamma_gradients.transpose(),
    )

    SmashGradients = return_smash.grad

    SmashGradients = np.array(SmashGradients, dtype="float64")

    gradients_cp = SmashGradients[0 : model_gamma.routing_mesh.nb_nodes]
    gradients_ct = SmashGradients[model_gamma.routing_mesh.nb_nodes :]
    gradients = np.concatenate((gradients_cp, gradients_ct), axis=0)

    print(f"cost=", np.float64(cost))
    return np.float64(cost), np.array(gradients, dtype="float64")


# Manque la normalisation des paramètre ??? en log ? entre 0 et 1 ?
def sbs_optimize(
    input_smash_model=None,
    input_model_gamma=None,
    control_parameters_list=["cp", "hc", "sc"],
    observations=None,
    maxiter=10,
    bounds={
        "cp": [0.1, 1000.0],
        "hc": [0.5, 10],
        "sc": [1.0, 3.0],
    },
):

    smash_model = input_smash_model.copy()
    model_gamma = input_model_gamma.copy()

    if observations is None:
        observations = gamma.smashplug.SmashDataVectorsToGrid(
            smash_model.response_data.q,
            model_gamma,
            smash_dt=smash_model.setup.dt,
        )

    if observations.shape != model_gamma.routing_results.discharges.shape:
        raise ValueError(
            f"Observations vectors has not the same shape ({observations.shape}) than the outputs discharges of Gamma ({model_gamma.routing_results.discharges.shape})"
        )

    ControlVector = gamma.smashplug.GetUniformModelParameters(
        smash_model,
        model_gamma,
        control_parameters_list=control_parameters_list,
        bounds=bounds,
    )

    n = len(ControlVector["X"])

    sdx = np.zeros(n)

    y_wa = ControlVector["X"]
    z_wa = np.copy(y_wa)

    # % Set np.inf values for unbounded/semi-unbounded controls
    l_wa = ControlVector["boundaries"][:, 0]
    u_wa = ControlVector["boundaries"][:, 1]

    gx = gamma.smashplug.ComputeCost(
        y_wa, ControlVector, smash_model, model_gamma, observations
    )

    ga = gx
    clg = 0.7 ** (1 / n)
    ddx = 0.64
    dxn = ddx
    ia = iaa = iam = -1
    jfa = jfaa = 0
    nfg = 1

    message = "STOP: TOTAL NO. of ITERATIONS REACHED LIMIT"

    print(
        f"{' ' * 4}At iterate {0:>5}    nfg = {nfg:>5}    J = {gx:>.5e}    ddx = {ddx:>4.2f}"
    )

    for iter in range(1, maxiter * n + 1):
        dxn = min(dxn, ddx)
        if ddx > 2:
            ddx = dxn

        for i in range(n):
            x_wa = np.copy(y_wa)

            for j in range(1, 3):
                jf = 2 * j - 3
                if i == iaa and jf == -jfaa:
                    continue
                if y_wa[i] <= l_wa[i] and jf < 0:
                    continue
                if y_wa[i] >= u_wa[i] and jf > 0:
                    continue

                x_wa[i] = y_wa[i] + jf * ddx
                x_wa[i] = max(min(x_wa[i], u_wa[i]), l_wa[i])

                ControlVector["X"] = x_wa

                # run
                cost = gamma.smashplug.ComputeCost(
                    x_wa,
                    ControlVector,
                    smash_model,
                    model_gamma,
                    observations,
                )

                nfg += 1

                if cost < gx:
                    z_wa = np.copy(x_wa)
                    gx = cost
                    ia = i
                    jfa = jf

        iaa = ia
        jfaa = jfa

        if ia > -1:
            y_wa = np.copy(z_wa)

            sdx *= clg
            sdx[ia] = (1.0 - clg) * jfa * ddx + clg * sdx[ia]

            iam += 1

            if iam + 1 > 2 * n:
                ddx *= 2
                iam = 0

            if gx < ga - 2:
                ga = gx
        else:
            ddx /= 2
            iam = -1

        if iter > 4 * n:
            for i in range(n):
                x_wa[i] = y_wa[i] + sdx[i]
                x_wa[i] = max(min(x_wa[i], u_wa[i]), l_wa[i])

            ControlVector["X"] = x_wa

            cost = gamma.smashplug.ComputeCost(
                x_wa, ControlVector, smash_model, model_gamma, observations
            )

            nfg += 1

            if cost < gx:
                gx = cost
                jfaa = 0
                y_wa = np.copy(x_wa)
                z_wa = np.copy(x_wa)

                if gx < ga - 2:
                    ga = gx

        ia = -1

        converged = ddx < 0.01

        if (iter % n == 0) or converged:
            iteration = iter // n + (iter % n > 0)

            print(
                f"{' ' * 4}At iterate {iteration:>5}    nfg = {nfg:>5}    J = {gx:>.5e}    "
                f"ddx = {ddx:>4.2f}"
            )

        if converged:
            message = "CONVERGENCE: DDX < 0.01"
            break

    ControlVector["X"] = z_wa

    gamma.smashplug.SetUniformModelParameters(
        ControlVector, smash_model, model_gamma
    )

    # Run the direct coupled model Gamma o Smash-model_gamma
    gamma.smashplug.RunCoupledModel(smash_model, model_gamma)

    return (ControlVector, smash_model, model_gamma)


# calibrate smash with nelder-mead
def calibration_uniform_smash(
    model_smash_bck,
    control=["cp", "ct", "llr"],
    bounds=None,
    warmup=0,
    maxiter=10,
):

    def smash_cost(X, control, model, state, start_eval):
        if start_eval is None:
            start_eval = model.setup.start_time

        for i, ctrl in enumerate(control):
            model.set_rr_parameters(ctrl, X[i])

        model.forward_run()

        crit = smash.evaluation(
            model,
            metric="nse",
            start_eval=start_eval,
            end_eval=model.setup.end_time,
        )
        cost = 1.0 - crit[0, 0]
        print(f"At iteration {state['iter']}, J0={cost}")

        if not os.path.exists("minimisation_cost.txt"):
            with open("minimisation_cost.txt", "a") as f:
                f.write("Iter Catchment J0\n")

        with open("minimisation_cost.txt", "a") as f:
            f.write(f"{state['iter']} " + model.mesh.code[0] + f" {cost}\n")

        state.update({"iter": state["iter"] + 1})

        return cost

    model_smash = model_smash_bck.copy()

    X = np.zeros((len(control)))
    for i, ctrl in enumerate(control):
        X[i] = np.mean(
            model_smash.get_rr_parameters(ctrl),
            where=np.bool(model_smash.mesh.active_cell),
        )

    scipy_bounds = []
    for key, value in bounds.items():
        if key in control:
            scipy_bounds.append(value)

    start_eval = (
        datetime.datetime.fromisoformat(model_smash.setup.start_time)
        + datetime.timedelta(days=warmup)
    ).strftime("%Y-%m-%d %H:%M")

    state = {"iter": 0}
    res = scipy.optimize.minimize(
        smash_cost,
        X,
        args=(control, model_smash, state, start_eval),
        method="Nelder-Mead",
        bounds=scipy_bounds,
        options={
            "disp": True,
            "maxiter": maxiter,
        },
    )

    for i, ctrl in enumerate(control):
        model_smash.set_rr_parameters(ctrl, res.x[i])

    model_smash.forward_run()

    return model_smash
