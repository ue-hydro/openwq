
// Copyright 2026, Diogo Costa, diogo.costa@uevora.pt
// This file is part of OpenWQ model.

// This program, openWQ, is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) aNCOLS later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.

// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <http://www.gnu.org/licenses/>.

#include "models_CH/headerfile_CH.hpp"
#include <unistd.h>  // for getcwd
#include <climits>   // for PATH_MAX
#include <algorithm> // for std::max

// Helper function to resolve relative paths
static std::string resolve_path(const std::string& path) {
    // If path is already absolute, return as-is
    if (!path.empty() && path[0] == '/') {
        return path;
    }
    // Get current working directory and prepend to relative path
    char cwd[PATH_MAX];
    if (getcwd(cwd, sizeof(cwd)) != nullptr) {
        return std::string(cwd) + "/" + path;
    }
    // Fallback: return original path
    return path;
}

/* #################################################
// Parse biogeochemical expressions
################################################# */
void OpenWQ_CH_model::phreeqc_setup(
    OpenWQ_json& OpenWQ_json,
    OpenWQ_hostModelconfig& OpenWQ_hostModelconfig,
    OpenWQ_wqconfig& OpenWQ_wqconfig,
    OpenWQ_vars& OpenWQ_vars,
    OpenWQ_units& OpenWQ_units,
    OpenWQ_output& OpenWQ_output){
    int nx, ny, nz, nxyz;
    bool component_h2o;
    std::string  database, PHREEQC_filename;

    nxyz = 0;
    for (unsigned int icmp=0;icmp<OpenWQ_hostModelconfig.get_num_HydroComp();icmp++) {
        nx = OpenWQ_hostModelconfig.get_HydroComp_num_cells_x_at(icmp);
        ny = OpenWQ_hostModelconfig.get_HydroComp_num_cells_y_at(icmp);
        nz = OpenWQ_hostModelconfig.get_HydroComp_num_cells_z_at(icmp);
        nxyz += nx*ny*nz;
    }

    // PhreeqcRM splits its cells over the threads requested in the master file
    // (COMPUTATIONAL_SETTINGS > USE_NUM_THREADS). It was fixed at one thread
    // because calc_dens() crashed with several; density and saturation are now
    // set by OpenWQ before the first RunCells (UseSolutionDensityVolume(false)), so
    // PHREEQC no longer computes them.
    // Threads. Without COMPUTATIONAL_SETTINGS > PHREEQC_NUM_THREADS (the default), PhreeqcRM takes the
    // USE_NUM_THREADS threads and OpenWQ's own loops (transport, sources, output) run on one: in a PHREEQC run they
    // are a small share of the time, and their threads only add overhead (an EQ basin of 75 reaction cells ran in
    // 55 s instead of 77 s with 8 threads; the results do not depend on the threads). With PHREEQC_NUM_THREADS given,
    // PhreeqcRM takes those and OpenWQ's own loops keep USE_NUM_THREADS.
    const bool split_default = OpenWQ_wqconfig.phreeqc_num_threads <= 0;
    int nthreads = std::max(1, split_default ? OpenWQ_wqconfig.get_num_threads_requested()
                                             : OpenWQ_wqconfig.phreeqc_num_threads);
    // PhreeqcRM refuses more threads than reaction cells (CreateMapping fails, and the run then crashed). The cells
    // that react are those of the compartments with a reaction block in BIOGEOCHEMISTRY_CONFIGURATION (setIC_phreeqc
    // leaves the others out); when none has one, every cell runs. Cap the threads at that number.
    {
        int n_react = 0;
        const json& bgc_all = OpenWQ_json.Config["BIOGEOCHEMISTRY_CONFIGURATION"];
        for (unsigned int icmp = 0; icmp < OpenWQ_hostModelconfig.get_num_HydroComp(); icmp++) {
            const std::string cname = OpenWQ_hostModelconfig.get_HydroComp_name_at(icmp);
            if (!bgc_all.is_object() || !bgc_all.contains(cname)) continue;
            bool reactive = false;
            for (const char* blk : {"EQUILIBRIUM_PHASES", "EXCHANGE", "SURFACE", "GAS_PHASE", "SOLID_SOLUTIONS", "KINETICS"})
                if (bgc_all[cname].contains(blk) && bgc_all[cname][blk].is_number()
                        && bgc_all[cname][blk].get<int>() >= 0) reactive = true;
            if (reactive)
                n_react += OpenWQ_hostModelconfig.get_HydroComp_num_cells_x_at(icmp)
                         * OpenWQ_hostModelconfig.get_HydroComp_num_cells_y_at(icmp)
                         * OpenWQ_hostModelconfig.get_HydroComp_num_cells_z_at(icmp);
        }
        const int n_run = (n_react > 0 && n_react < nxyz) ? n_react : nxyz;
        if (nthreads > n_run) {
            std::string m = "<OpenWQ> PHREEQC: " + std::to_string(nthreads) + " threads requested for "
                + std::to_string(n_run) + " reaction cells: PhreeqcRM runs with " + std::to_string(n_run) + " threads";
            OpenWQ_output.ConsoleLog(OpenWQ_wqconfig, m, true, true);
            nthreads = std::max(1, n_run);
        }
    }
    std::string msg_string = "<OpenWQ> PHREEQC: Creating PhreeqcRM with nxyz=" + std::to_string(nxyz)
        + ", nthreads=" + std::to_string(nthreads);
    OpenWQ_output.ConsoleLog(OpenWQ_wqconfig, msg_string, true, true);
    if (split_default && OpenWQ_wqconfig.get_num_threads_requested() > 1) {
        OpenWQ_wqconfig.set_num_threads_requested(1);
        msg_string = "<OpenWQ> PHREEQC: OpenWQ's own loops run on 1 thread, PhreeqcRM on " + std::to_string(nthreads)
            + " (set COMPUTATIONAL_SETTINGS > PHREEQC_NUM_THREADS to choose both)";
        OpenWQ_output.ConsoleLog(OpenWQ_wqconfig, msg_string, true, true);
    }

    OpenWQ_wqconfig.CH_model->PHREEQC->phreeqcrm = std::unique_ptr<PhreeqcRM>(new PhreeqcRM(nxyz, nthreads));

    // Load rebalancing between the threads of PhreeqcRM (COMPUTATIONAL_SETTINGS PHREEQC_REBALANCE_FRACTION, default
    // PhreeqcRM's 0.5, and PHREEQC_REBALANCE_BY_CELL, default false: by the time of each thread). PhreeqcRM's own
    // default, by the time of each cell, misjudged the load with few cells per thread (8 threads no faster than 4 in
    // a basin of 21 reaction cells). Speed only: a cell gives the same result on any thread.
    if (OpenWQ_wqconfig.phreeqc_rebalance_fraction >= 0.0)
        OpenWQ_wqconfig.CH_model->PHREEQC->phreeqcrm->SetRebalanceFraction(OpenWQ_wqconfig.phreeqc_rebalance_fraction);
    OpenWQ_wqconfig.CH_model->PHREEQC->phreeqcrm->SetRebalanceByCell(OpenWQ_wqconfig.phreeqc_rebalance_by_cell == 1);
    if (nthreads > 1) {
        msg_string = "<OpenWQ> PHREEQC: load rebalancing fraction "
            + std::to_string(OpenWQ_wqconfig.CH_model->PHREEQC->phreeqcrm->GetRebalanceFraction())
            + ", by " + (OpenWQ_wqconfig.CH_model->PHREEQC->phreeqcrm->GetRebalanceByCell() ? "cell" : "thread");
        OpenWQ_output.ConsoleLog(OpenWQ_wqconfig, msg_string, true, true);
    }


    try {
        component_h2o = OpenWQ_json.BGC_module["COMPONENT_H2O"];
    } catch (...){
        component_h2o = true;
    }

    OpenWQ_wqconfig.CH_model->PHREEQC->phreeqcrm->SetComponentH2O(component_h2o);

    // Set error handler mode (0 = return error codes - safest for debugging)
    OpenWQ_wqconfig.CH_model->PHREEQC->phreeqcrm->SetErrorHandlerMode(0);

    OpenWQ_wqconfig.CH_model->PHREEQC->phreeqcrm->SetFilePrefix("phreeqc");
    OpenWQ_wqconfig.CH_model->PHREEQC->phreeqcrm->OpenFiles();

    database = OpenWQ_json.BGC_module["DATABASE"];
    std::string database_fullpath = resolve_path(database);
    msg_string = "<OpenWQ> PHREEQC: Loading database from: " + database_fullpath;
    OpenWQ_output.ConsoleLog(OpenWQ_wqconfig, msg_string, true, true);

    IRM_RESULT status = OpenWQ_wqconfig.CH_model->PHREEQC->phreeqcrm->LoadDatabase(database_fullpath);
    if (status != IRM_OK) {
        msg_string = "<OpenWQ> ERROR: PHREEQC LoadDatabase failed for: " + database_fullpath
            + " (error code: " + std::to_string(status) + ")";
        OpenWQ_output.ConsoleLog(OpenWQ_wqconfig, msg_string, true, true);
        exit(EXIT_FAILURE);
    }
    msg_string = "<OpenWQ> PHREEQC: Database loaded successfully";
    OpenWQ_output.ConsoleLog(OpenWQ_wqconfig, msg_string, true, true);

    PHREEQC_filename = OpenWQ_json.BGC_module["FILEPATH"];
    std::string phreeqc_fullpath = resolve_path(PHREEQC_filename);
    msg_string = "<OpenWQ> PHREEQC: Running input file: " + phreeqc_fullpath;
    OpenWQ_output.ConsoleLog(OpenWQ_wqconfig, msg_string, true, true);

    status = OpenWQ_wqconfig.CH_model->PHREEQC->phreeqcrm->RunFile(true, true, true, phreeqc_fullpath);
    if (status != IRM_OK) {
        msg_string = "<OpenWQ> ERROR: PHREEQC RunFile failed for: " + PHREEQC_filename
            + " (error code: " + std::to_string(status) + ")";
        OpenWQ_output.ConsoleLog(OpenWQ_wqconfig, msg_string, true, true);
        exit(EXIT_FAILURE);
    }
    msg_string = "<OpenWQ> PHREEQC: Input file executed successfully";
    OpenWQ_output.ConsoleLog(OpenWQ_wqconfig, msg_string, true, true);

    // The input file also runs in the workers (they need its RATES, CALCULATE_VALUES
    // and species), where it creates its numbered reactants (SOLUTION 1, EXCHANGE 1,
    // KINETICS 1, ...) in the worker cells of the same numbers. InitialPhreeqc2Module
    // replaces only the blocks that a compartment sets, so a cell whose compartment
    // has no EXCHANGE (index -1) kept the file's EXCHANGE n when its cell number was
    // n (chemistry cell 1, soil layer 2, kept the exchanger with "EXCHANGE" removed
    // from the configuration). Delete them in the workers: every cell then holds
    // only the blocks of its compartment.
    status = OpenWQ_wqconfig.CH_model->PHREEQC->phreeqcrm->RunString(true, false, false, "DELETE\n    -all\n");
    if (status != IRM_OK) {
        msg_string = "<OpenWQ> ERROR: PHREEQC could not delete the reactants of the input file in the workers"
            " (error code: " + std::to_string(status) + ")";
        OpenWQ_output.ConsoleLog(OpenWQ_wqconfig, msg_string, true, true);
        exit(EXIT_FAILURE);
    }

    // Set units BEFORE FindComponents
    // Units: 1 = mg/kgw, 2 = mol/kgw, 3 = kg/kgs
    OpenWQ_wqconfig.CH_model->PHREEQC->phreeqcrm->SetUnitsSolution(2);  // 2 = mol/kgw (PHREEQC default)

    // Keep the aqueous species of every cell after each RunCells: phreeqc_run
    // uses them to move the charge, H and O carried by the mobile components
    // (must be set before FindComponents).
    OpenWQ_wqconfig.CH_model->PHREEQC->phreeqcrm->SetSpeciesSaveOn(true);

    // OpenWQ never reads the selected output of PhreeqcRM (CALCULATE_VALUES are evaluated in a separate IPhreeqc,
    // phreeqc_calc_value). With it on (the PhreeqcRM default) every thread runs a dummy SOLUTION before each RunCells
    // to lay out the selected-output columns.
    OpenWQ_wqconfig.CH_model->PHREEQC->phreeqcrm->SetSelectedOutputOn(false);

    // FindComponents must be called on the production PhreeqcRM instance
    int ncomp = OpenWQ_wqconfig.CH_model->PHREEQC->phreeqcrm->FindComponents();
    msg_string = "<OpenWQ> PHREEQC FindComponents returned: " + std::to_string(ncomp);
    OpenWQ_output.ConsoleLog(OpenWQ_wqconfig, msg_string, true, true);

    int num_chem_check = OpenWQ_wqconfig.CH_model->PHREEQC->phreeqcrm->GetComponentCount();
    msg_string = "<OpenWQ> PHREEQC GetComponentCount: " + std::to_string(num_chem_check);
    OpenWQ_output.ConsoleLog(OpenWQ_wqconfig, msg_string, true, true);

    if (num_chem_check > 0 && (unsigned int)num_chem_check != OpenWQ_wqconfig.CH_model->PHREEQC->num_chem) {
        msg_string =
            "<OpenWQ> WARNING: PHREEQC production grid has "
            + std::to_string(num_chem_check)
            + " components, but "
            + std::to_string(OpenWQ_wqconfig.CH_model->PHREEQC->num_chem)
            + " were found during config. Updating to production value.";
        OpenWQ_output.ConsoleLog(OpenWQ_wqconfig, msg_string, true, true);
        OpenWQ_wqconfig.CH_model->PHREEQC->num_chem = (unsigned int)num_chem_check;
    }

    // Each PhreeqcRM cell stands for 1 L of water: OpenWQ passes concentrations
    // (mass / host water volume) and converts the results back with the host
    // volume, so a cell holds water only. The representative volume is 1 L and
    // the porosity must be 1. PhreeqcRM's default porosity is 0.1, which made
    // every cell 0.1 kg of water: kinetic rates written per litre (moles of
    // reaction per step) then ran 10 times too fast, and the amounts in
    // EXCHANGE, SURFACE and EQUILIBRIUM_PHASES were 10 times too concentrated.
    // Saturation and density are set to 1 before every RunCells (phreeqc_run.cpp
    // and setIC_phreeqc). The representative volume is NOT set to the host
    // volumes (millions of litres cause convergence failures).
    {
        std::vector<double> rv_one(nxyz, 1.0), porosity_one(nxyz, 1.0);
        OpenWQ_wqconfig.CH_model->PHREEQC->phreeqcrm->SetRepresentativeVolume(rv_one);
        OpenWQ_wqconfig.CH_model->PHREEQC->phreeqcrm->SetPorosity(porosity_one);
    }

    // Log component names
    std::vector<std::string> components = OpenWQ_wqconfig.CH_model->PHREEQC->phreeqcrm->GetComponents();
    msg_string = "<OpenWQ> PHREEQC components:";
    for (size_t i = 0; i < components.size(); i++) {
        msg_string += " [" + std::to_string(i) + "]=" + components[i];
    }
    OpenWQ_output.ConsoleLog(OpenWQ_wqconfig, msg_string, true, true);

    // DEBUG: Verify phreeqcrm pointer is valid before GetGfw
    msg_string = "<OpenWQ> PHREEQC DEBUG: phreeqcrm pointer before GetGfw: "
        + std::to_string((uintptr_t)OpenWQ_wqconfig.CH_model->PHREEQC->phreeqcrm.get());
    OpenWQ_output.ConsoleLog(OpenWQ_wqconfig, msg_string, true, true);

    // ########################################################
    // Retrieve gram-formula weights (GFW) for every component. These are
    // needed to convert between OpenWQ mass [g] and PHREEQC molality
    // [mol/kgw]. Without them phreeqc_run falls back to GFW=1.0, silently
    // corrupting the unit conversion (concentrations off by the molar mass).
    // ########################################################
    OpenWQ_wqconfig.CH_model->PHREEQC->gfw =
        OpenWQ_wqconfig.CH_model->PHREEQC->phreeqcrm->GetGfw();
    if (OpenWQ_wqconfig.CH_model->PHREEQC->gfw.size()
            != (size_t)OpenWQ_wqconfig.CH_model->PHREEQC->num_chem) {
        msg_string = "<OpenWQ> WARNING: PHREEQC GFW count ("
            + std::to_string(OpenWQ_wqconfig.CH_model->PHREEQC->gfw.size())
            + ") != component count ("
            + std::to_string(OpenWQ_wqconfig.CH_model->PHREEQC->num_chem)
            + "); unit conversion may fall back to GFW=1.0.";
    } else {
        msg_string = "<OpenWQ> PHREEQC: GFW retrieved for "
            + std::to_string(OpenWQ_wqconfig.CH_model->PHREEQC->gfw.size())
            + " components";
    }
    OpenWQ_output.ConsoleLog(OpenWQ_wqconfig, msg_string, true, true);

    // DEBUG: Confirm phreeqc_setup completed successfully
    msg_string = "<OpenWQ> PHREEQC DEBUG: phreeqc_setup completed. phreeqcrm pointer: "
        + std::to_string((uintptr_t)OpenWQ_wqconfig.CH_model->PHREEQC->phreeqcrm.get());
    OpenWQ_output.ConsoleLog(OpenWQ_wqconfig, msg_string, true, true);
}
