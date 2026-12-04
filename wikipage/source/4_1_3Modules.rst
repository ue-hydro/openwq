Modules
==================================

The ``MODULES`` block in the :doc:`Master configuration <4_1_1Master>` specifies the module selections for biogeochemistry, dissolved transport, lateral exchange, sediment transport, and sorption isotherms. Each module is configured through its own JSON file, referenced from the master configuration. The sections below describe each module type and its available options.


BIOGEOCHEMISTRY
~~~~~~~~~~~~~~~~

OpenWQ provides two biogeochemistry engines. **NATIVE_BGC_FLEX** offers a flexible, user-defined kinetic reaction framework using the ExprTk library. **PHREEQC** integrates the USGS PHREEQC geochemical modeling engine for advanced equilibrium and kinetic geochemical calculations. The engine is selected by setting the ``BIOGEOCHEMISTRY`` field in the :doc:`Master configuration <4_1_1Master>`.


NATIVE_BGC_FLEX
^^^^^^^^^^^^^^^^

The NATIVE_BGC_FLEX biogeochemistry module uses a flexible reaction framework. The configuration JSON file defines the chemical species and the transformation kinetics for each cycling framework.

For the PHREEQC geochemistry engine alternative, see the `PHREEQC`_ section below.

The biogeochemical cycling file is a JSON file that defines both the chemical species to include in the model configuration and the transformations that define each cycling framework.

**Principal Key 1**: ``MODULE_NAME``

+--------------------+-------------------------------------------------------+
| ``MODULE_NAME``    | Select the module name desired                        |
+--------------------+-------------------------------------------------------+

**Principal Key 2**: ``CHEMICAL_SPECIES``

+-----------------------------------+-------------------------------------------------------+
| ``LIST`` -> ``(i#)``              | - Numbered list of chemical species                   |
|                                   | - Example: ``"1":"NO3"``                              |
+-----------------------------------+-------------------------------------------------------+
| ``BGC_GENERAL_MOBILE_SPECIES``    | List of mobile species names (strings)                |
+-----------------------------------+-------------------------------------------------------+

**Principal Key 3**: ``CYCLING_FRAMEWORK``

+---------------------------------------------------------------+---------------------------------------------------------+
| ``<BGQ_cycle_name>``                                          | Define cycling framework names                          |
+---------------------------------------------------------------+---------------------------------------------------------+
| ``<BGQ_cycle_name>`` -> ``LIST_TRANSFORMATIONS`` -> ``(i#)``  | - List transformation names for each cycling framework  |
|                                                               | - Content: ``"index"``: ``"transformation_name"``       |
|                                                               | - Format: ``(i#): (s#)``                                |
|                                                               | - Example: ``"1": "mineralization"``                    |
+---------------------------------------------------------------+---------------------------------------------------------+
| ``(i#)`` -> ``CONSUMED``                                      | Species consumed. e.g, ``"NH4"``                        |
+---------------------------------------------------------------+---------------------------------------------------------+
| ``(i#)`` -> ``PRODUCED``                                      | Species produced, e.g., ``"NO3"``                       |
+---------------------------------------------------------------+---------------------------------------------------------+
| ``(i#)`` -> ``KINETICS``                                      | - Kinetics equation and time units                      |
|                                                               | - Content: [``equation``, ``units``]                    |
|                                                               | - Format: ``[(s#), (s#)]``                              |
|                                                               | - Example: ``["NO3 * k", "1/day"]``                     |
+---------------------------------------------------------------+---------------------------------------------------------+
| ``(i#)`` -> ``PARAMETER_NAMES``                               | List of parameter names in transformation equation      |
| ``(i#)`` -> ``PARAMETER_VALUES``                              | - Define parameter values for equation                  |
|                                                               | - Content: ``parameter_name``: ``value``                |
|                                                               | - Format: ``(s#): (f#)``                                |
|                                                               | - Example: ``"k": 0.001``                               |
+---------------------------------------------------------------+---------------------------------------------------------+

The symbol ``(i#)`` refers to a integer number sequence.. The symbol ``(s#)`` refers to a string input. The symbol ``<f#>`` refers to a float input value.

The Kinetics Equation is supported by the C++ Mathematical Expression Toolkit Library
`C++ Mathematical Expression Toolkit Library <http://www.partow.net/programming/exprtk/index.html>`_. The equations can be written with (1) multiple chemical species, (2) user-defined parameters (``PARAMETER_NAMES`` and ``PARAMETER_VALUES``), and (3) in-built hydrological model dependencies.

These model dependencies are tailored to each hydrological model. The available dependency variables are listed below for each supported host model.


Available Dependency Variables by Host Model
"""""""""""""""""""""""""""""""""""""""""""""

**MIZUROUTE** (river routing model):

+-------------------+-------------------------------------------------------+---------------+
| Variable Name     | Description                                           | Units         |
+===================+=======================================================+===============+
| ``T``             | Reach water temperature (from air temperature proxy)  | °C            |
+-------------------+-------------------------------------------------------+---------------+
| ``SWrad_Wm2``     | Incoming shortwave radiation at the reach             | W/m²          |
+-------------------+-------------------------------------------------------+---------------+

**SUMMA** (land surface / snow / soil model):

+-------------------+-------------------------------------------------------+---------------+
| Variable Name     | Description                                           | Units         |
+===================+=======================================================+===============+
| ``SM``            | Soil moisture (volumetric water content fraction)     | [-]           |
+-------------------+-------------------------------------------------------+---------------+
| ``Tair_K``        | Air temperature                                       | Kelvin [K]    |
+-------------------+-------------------------------------------------------+---------------+
| ``Tsoil_K``       | Soil temperature                                      | Kelvin [K]    |
+-------------------+-------------------------------------------------------+---------------+
| ``SWrad_Wm2``     | Incoming shortwave radiation at the surface           | W/m²          |
+-------------------+-------------------------------------------------------+---------------+

.. note::

   Dependency variables can be used directly in kinetic expressions. For example, a temperature-dependent reaction rate could be written as:
   ``"KINETICS": ["NO3 * k * exp(-Ea / (R * Tsoil_K))", "1/day"]``
   where ``Ea`` and ``R`` are user-defined parameters.



Example:

.. code-block:: json

    {
        "CHEMICAL_SPECIES": {
            "LIST": {
                "1": "NO3",
                "2": "NH4",
                "3": "SRP",
                "4": "partP",
            },
            "MOBILE_SPECIES": ["NO3", "NH4", "partP"]
        },
        "CYCLING_FRAMEWORKS": {
            "N_inorg": {
                "LIST_TRANSFORMATIONS":{
                    "1": "nitrification",
                    "2": "denitrification"
                },
                "1":{
                    "CONSUMED": "NH4",
                    "PRODUCED": "NO3",
                    "KINETICS": ["NH4 * k", "1/day"],
                    "PARAMETER_NAMES": ["k"],
                    "PARAMETER_VALUES":{
                        "k": 0.01
                    }
                },
                "2":{
                    "CONSUMED": "NO3",
                    "PRODUCED": "N2",
                    "KINETICS": ["NO3 * k / (p^2)", "1/day"],
                    "PARAMETER_NAMES": ["k","p"],
                    "PARAMETER_VALUES":{
                        "k": 0.01,
                        "p": 10
                    }
                }
            },
            "P_inorg": {
                "LIST_TRANSFORMATIONS":{
                    "1": "dynamic_equilibrium"
                },
                "1":{
                    "CONSUMED": "SRP",
                    "PRODUCED": "partP",
                    "KINETICS": ["SRP * k * Tsoil_K / 273.15", "1/day"],
                    "PARAMETER_NAMES": ["k"],
                    "PARAMETER_VALUES":{
                        "k": 0.01
                    }
                }
            }
        }
    }


BGC Templates Library
""""""""""""""""""""""

OpenWQ provides a library of pre-built BGC templates in ``supporting_scripts/Model_Config/config_support_lib/BGC_templates/``. These templates can be used as starting points or directly in your simulations.

**NATIVE_BGC_FLEX Templates:**

The ``NATIVE_BGC_FLEX/`` folder contains templates organized by category:

*Individual Chemicals* (``individual_chemicals/``):

+------------------------------+----------------------------------------------------------+
| Template                     | Description                                              |
+==============================+==========================================================+
| ``nitrogen_simple.json``     | Basic NH4/NO3/Org-N transformations                      |
+------------------------------+----------------------------------------------------------+
| ``nitrogen_full.json``       | Complete N cycle with O2 limitation, N2O, plant uptake   |
+------------------------------+----------------------------------------------------------+
| ``phosphorus_simple.json``   | Basic SRP/Org-P/Part-P cycling                           |
+------------------------------+----------------------------------------------------------+
| ``phosphorus_full.json``     | Full P cycle with redox-dependent release                |
+------------------------------+----------------------------------------------------------+
| ``dissolved_oxygen.json``    | Complete DO budget with reaeration, BOD, SOD, NOD        |
+------------------------------+----------------------------------------------------------+
| ``phytoplankton_algae.json`` | Multi-nutrient algal growth with zooplankton grazing     |
+------------------------------+----------------------------------------------------------+
| ``plant_uptake.json``        | Vegetation N/P uptake with litter cycling                |
+------------------------------+----------------------------------------------------------+
| ``carbon_organic.json``      | DOC/POC cycling with mineralization                      |
+------------------------------+----------------------------------------------------------+
| ``heavy_metals.json``        | Cu, Zn, Pb, Cd, Hg speciation and sorption               |
+------------------------------+----------------------------------------------------------+
| ``pathogens.json``           | E. coli, fecal coliforms, viruses decay                  |
+------------------------------+----------------------------------------------------------+
| ``pesticides.json``          | Generic pesticide fate with degradation                  |
+------------------------------+----------------------------------------------------------+
| ``silica.json``              | Dissolved silica for diatom modeling                     |
+------------------------------+----------------------------------------------------------+
| ``iron_manganese.json``      | Fe/Mn redox cycling                                      |
+------------------------------+----------------------------------------------------------+
| ``emerging_contaminants.json``| Pharmaceuticals, PFAS, microplastics, EDCs              |
+------------------------------+----------------------------------------------------------+
| ``groundwater_age.json``     | Age tracers: Tritium-3He, 14C, CFCs, SF6                 |
+------------------------------+----------------------------------------------------------+
| ``sediment_diagenesis.json`` | Lake/reservoir diagenesis: Multi-G OM, redox cascade    |
+------------------------------+----------------------------------------------------------+
| ``wetland_processing.json``  | BMP effectiveness: N/P removal, TSS, pathogens           |
+------------------------------+----------------------------------------------------------+
| ``tile_drainage.json``       | Agricultural drainage: NO3 leaching, P transport         |
+------------------------------+----------------------------------------------------------+
| ``pH_alkalinity.json``       | Explicit pH/ALK dynamics, carbonate system, AMD          |
+------------------------------+----------------------------------------------------------+

*Popular Model Frameworks* (``popular_models/``):

+------------------------------+----------------------------------------------------------+
| Template                     | Description                                              |
+==============================+==========================================================+
| ``SWAT_full_nutrients.json`` | SWAT-style N/P/C cycling with soil processes             |
+------------------------------+----------------------------------------------------------+
| ``QUAL2E_stream.json``       | Classic stream DO-BOD-nutrients-algae model              |
+------------------------------+----------------------------------------------------------+
| ``HYPE_nutrients.json``      | Nordic-style N/P cycling with wetland retention          |
+------------------------------+----------------------------------------------------------+
| ``WASP8_eutrophication.json``| Multi-algae groups with sediment diagenesis              |
+------------------------------+----------------------------------------------------------+

*Thermodynamic-Kinetic Templates* (``thermodynamic/templates/``):

These advanced templates include thermodynamic control of reaction rates using the F_T factor from Jin & Bethke (2003, 2007). The thermodynamic potential factor (F_T) ranges from 0 to 1 and modifies reaction rates based on Gibbs free energy availability.

+----------------------------------------+----------------------------------------------------------+
| Template                               | Description                                              |
+========================================+==========================================================+
| ``aerobic_respiration.json``           | O2 respiration (ΔG° = -125 kJ/mol e-)                    |
+----------------------------------------+----------------------------------------------------------+
| ``nitrification.json``                 | Two-step NH4 → NO2 → NO3 oxidation                       |
+----------------------------------------+----------------------------------------------------------+
| ``denitrification_thermodynamic.json`` | NO3 → N2 reduction (ΔG° = -119 kJ/mol e-)                |
+----------------------------------------+----------------------------------------------------------+
| ``anammox.json``                       | Anaerobic NH4 + NO2 → N2 (ΔG° = -357 kJ/mol)             |
+----------------------------------------+----------------------------------------------------------+
| ``manganese_reduction.json``           | Mn(IV) → Mn(II) reduction (ΔG° = -95 kJ/mol e-)          |
+----------------------------------------+----------------------------------------------------------+
| ``iron_reduction.json``                | Fe(III) → Fe(II) reduction (ΔG° = -50 kJ/mol e-)         |
+----------------------------------------+----------------------------------------------------------+
| ``sulfate_reduction.json``             | SO4 → H2S reduction (ΔG° = -25 kJ/mol e-)                |
+----------------------------------------+----------------------------------------------------------+
| ``methanogenesis.json``                | CO2 → CH4 (ΔG° = -20 kJ/mol e-)                          |
+----------------------------------------+----------------------------------------------------------+
| ``redox_cascade_thermodynamic.json``   | O2, NO3, SO4 competition model                           |
+----------------------------------------+----------------------------------------------------------+
| ``full_sediment_diagenesis.json``      | Complete redox ladder with 13 reactions                  |
+----------------------------------------+----------------------------------------------------------+

The thermodynamic approach automatically enforces the **redox ladder** - reactions with higher energy yield suppress lower-energy pathways. This is achieved through the F_T term:

.. code-block:: none

   F_T = 1 - exp(-(ΔG_available - ΔG_min) / (χ × R × T))

where ΔG_available is the Gibbs free energy from the reaction, ΔG_min is the minimum energy for ATP synthesis (~45 kJ/mol), χ is the stoichiometric number, R is the gas constant, and T is temperature in Kelvin.

Example thermodynamic kinetics expression:

.. code-block:: json

   "KINETICS": ["k * X * (NO3/(Km+NO3)) * (DOC/(Km_DOC+DOC)) * (1 - exp(-((119-45)/(2*0.008314*(T+273)))))", "mg/L/day"]


New Advanced Templates (v2.0)
""""""""""""""""""""""""""""""

**Dissolved Oxygen Balance** (``dissolved_oxygen.json``):

Complete dissolved oxygen budget for streams and rivers, including:

* **Reaeration** — Atmospheric oxygen exchange with multiple empirical formulas (Owens, O'Connor-Dobbins, Churchill, Tsivoglou)
* **Photosynthesis** — Oxygen production by phytoplankton (Steele photoinhibition model)
* **Algal respiration** — 24-hour oxygen consumption by algae
* **BOD decay** — Fast and slow carbonaceous BOD fractions with Michaelis-Menten O2 limitation
* **BOD settling** — Particulate BOD removal to sediments
* **Nitrification NOD** — Nitrogenous oxygen demand (4.57 mg O2/mg NH4-N)
* **Sediment oxygen demand** — Benthic respiration (SOD)
* **COD oxidation** — Chemical oxygen demand from reduced substances

Also includes a simplified ``DO_BALANCE_SIMPLE`` framework for Streeter-Phelps screening analysis.

**Phytoplankton/Algae Dynamics** (``phytoplankton_algae.json``):

Multi-nutrient phytoplankton growth model based on WASP8 eutrophication framework:

* **Phytoplankton growth** — Light-limited (Steele model) and nutrient-limited (Michaelis-Menten)
* **Nitrogen uptake** — Preferential NH4 uptake, NO3 as secondary source
* **Phosphorus uptake** — Redfield stoichiometry (C:N:P = 106:16:1)
* **Respiration** — Basal metabolism with temperature dependence
* **Mortality** — Non-predatory death and cell lysis
* **Settling** — Gravitational settling of algal biomass
* **Zooplankton grazing** — Ivlev grazing formulation with predation on phytoplankton
* **Zooplankton dynamics** — Respiration and density-dependent mortality
* **Chlorophyll-a tracking** — Biomass proxy with variable Chla:C ratio

**Plant Uptake Module** (``plant_uptake.json``):

Vegetation nutrient cycling based on SWAT/HYPE frameworks:

* **NO3 uptake** — Nitrate uptake with seasonal growth modulation
* **NH4 uptake** — Preferential ammonium uptake (less energy required)
* **PO4 uptake** — Phosphorus uptake with Michaelis-Menten kinetics
* **Senescence** — Nutrient release during litterfall with retranslocation
* **Litter mineralization** — Decomposition of litter N, P, C to mineral forms
* **Riparian buffer** — Enhanced uptake and denitrification in riparian zones

Each template includes ``PLANT_UPTAKE_FULL``, ``PLANT_UPTAKE_SIMPLE``, and ``RIPARIAN_BUFFER`` cycling frameworks.

**Emerging Contaminants** (``emerging_contaminants.json``):

Comprehensive framework for micropollutants and emerging contaminants:

* **Pharmaceuticals** — Antibiotics (sulfamethoxazole, ciprofloxacin), analgesics (ibuprofen, diclofenac), hormones (estradiol, EE2), psychiatric drugs (carbamazepine)
* **Personal Care Products (PPCPs)** — Fragrances, UV filters (oxybenzone), antimicrobials (triclosan)
* **PFAS** — Per- and polyfluoroalkyl substances (PFOA, PFOS, GenX) with extreme persistence
* **Microplastics** — Fibers, fragments, beads with settling, aggregation, biofouling
* **Endocrine Disruptors (EDCs)** — Estrogens, bisphenol A, phthalates

Key processes modeled:

* Biodegradation (temperature-dependent, compound-specific rates)
* Photolysis (light-dependent, with depth attenuation)
* Sorption to sediments and organic matter
* Volatilization (for fragrances)
* Settling and aggregation (for microplastics)

Includes ``PHARMACEUTICALS``, ``PPCPS``, ``PFAS``, ``MICROPLASTICS``, ``ENDOCRINE_DISRUPTORS``, and simplified ``EMERGING_SIMPLE`` cycling frameworks.

**Groundwater Age Tracking** (``groundwater_age.json``):

Environmental tracer framework for groundwater residence time estimation:

* **Mean Age Tracking** — Direct age accumulation (1 day/day)
* **Binary Age Fractions** — Young (<50 yr) vs old water mixing
* **CFC Tracers** — CFC-11, CFC-12, CFC-113 (post-1940s water)
* **SF6 Tracer** — Modern tracer (post-1990), terrigenic sources
* **Tritium-3He** — Bomb-peak dating (t½ = 12.32 yr), 3He ingrowth
* **Carbon-14** — Radiocarbon dating (t½ = 5730 yr) for old groundwater
* **Conservative Tracers** — Generic tracers for flow path delineation

Includes ``MEAN_AGE_TRACKING``, ``CFC_TRACERS``, ``SF6_TRACER``, ``TRITIUM_HELIUM``, ``CARBON14``, and ``CONSERVATIVE_TRACERS`` cycling frameworks.

**Sediment Diagenesis** (``sediment_diagenesis.json``):

Lake and reservoir sediment diagenesis based on DiToro (2001) and Berner (1980):

* **Multi-G Organic Matter** — Labile (G1), intermediate (G2), and refractory (G3) fractions with different decay rates
* **Redox Cascade** — Thermodynamic sequence: O2 → NO3 → Mn(IV) → Fe(III) → SO4 → methanogenesis
* **Phosphorus Cycling** — Redox-dependent P release from Fe(OH)3, internal loading
* **Nitrogen Cycling** — Coupled nitrification-denitrification, NH4 flux, anammox
* **Methane Ebullition** — CH4 bubble release when exceeding solubility

Includes ``MULTI_G_ORGANIC_MATTER``, ``REDOX_CASCADE``, ``PHOSPHORUS_CYCLING``, ``NITROGEN_CYCLING``, and ``METHANE_EBULLITION`` cycling frameworks.

**Wetland Processing Module** (``wetland_processing.json``):

Treatment wetland effectiveness based on Kadlec & Wallace (2009):

* **Nitrogen Removal** — Denitrification, plant uptake, algal assimilation (40-70% removal)
* **Phosphorus Removal** — Sorption, sedimentation, accretion (30-60% removal)
* **TSS Removal** — Settling, vegetation filtration (70-95% removal)
* **BOD Decay** — Aerobic and anaerobic degradation
* **Pathogen Removal** — E. coli and fecal coliform die-off, UV inactivation
* **k-C* Design Model** — First-order areal removal with background concentration

Includes ``NITROGEN_WETLAND``, ``PHOSPHORUS_WETLAND``, ``TSS_REMOVAL``, ``BOD_WETLAND``, ``PATHOGEN_WETLAND``, and ``KC_STAR_MODEL`` cycling frameworks.

**Tile Drainage Nutrient Export** (``tile_drainage.json``):

Agricultural watershed tile drainage based on DRAINMOD and SWAT:

* **Nitrate Leaching** — Matrix flow and preferential flow to tile drains
* **Phosphorus Transport** — Dissolved P leaching, particulate P via macropores, legacy P release
* **Snowmelt Flush** — Enhanced nutrient export during snowmelt (30-50% of annual load)
* **Controlled Drainage** — Reduced drainage and enhanced denitrification
* **Saturated Buffers** — Denitrification and plant uptake treatment (40-90% N removal)

Includes ``NITRATE_LEACHING``, ``PHOSPHORUS_TILE``, ``SNOWMELT_FLUSH``, ``CONTROLLED_DRAINAGE``, and ``SATURATED_BUFFER`` cycling frameworks.

**pH and Alkalinity Dynamics** (``pH_alkalinity.json``):

Explicit pH/alkalinity tracking for NATIVE_BGC_FLEX:

* **Carbonate Equilibrium** — CO2-HCO3-CO3 system with gas exchange
* **Alkalinity Production** — Weathering, denitrification, sulfate reduction, ammonification
* **Alkalinity Consumption** — Nitrification, sulfide oxidation, calcification
* **Acid Mine Drainage** — Pyrite oxidation, Fe/Al hydrolysis, limestone neutralization
* **Organic Acids** — DOC contribution to acidity, photodegradation
* **Buffer Intensity** — Acid Neutralizing Capacity (ANC) tracking

Includes ``CARBONATE_EQUILIBRIUM``, ``ALKALINITY_PRODUCTION``, ``ALKALINITY_CONSUMPTION``, ``ACID_MINE_DRAINAGE``, ``ORGANIC_ACIDS``, and ``BUFFER_INTENSITY`` cycling frameworks.


**PHREEQC Templates:**

The ``PHREEQC/templates/`` folder contains geochemical equilibrium and kinetic templates:

*Equilibrium Templates:*

+----------------------------------+----------------------------------------------------------+
| Template                         | Description                                              |
+==================================+==========================================================+
| ``major_ions_equilibrium.pqi``   | Ca, Mg, Na, K, Cl, SO4, HCO3 speciation                  |
+----------------------------------+----------------------------------------------------------+
| ``nitrogen_speciation.pqi``      | NH4/NH3, NO2, NO3 aqueous speciation with redox          |
+----------------------------------+----------------------------------------------------------+
| ``phosphorus_minerals.pqi``      | PO4 speciation with mineral saturation                   |
+----------------------------------+----------------------------------------------------------+
| ``trace_metals.pqi``             | Fe, Mn, Cu, Zn complexation and redox                    |
+----------------------------------+----------------------------------------------------------+

*Kinetic Templates (v2.0):*

+--------------------------------------+----------------------------------------------------------+
| Template                             | Description                                              |
+======================================+==========================================================+
| ``dissolved_oxygen_kinetics.pqi``    | DO balance with BOD decay, nitrification NOD, SOD        |
+--------------------------------------+----------------------------------------------------------+
| ``phytoplankton_kinetics.pqi``       | Algal growth, respiration, mortality, zooplankton        |
+--------------------------------------+----------------------------------------------------------+
| ``plant_uptake_kinetics.pqi``        | Vegetation N/P uptake, litter mineralization             |
+--------------------------------------+----------------------------------------------------------+
| ``emerging_contaminants_kinetics.pqi``| Pharmaceuticals, PFAS, EDCs with decay rates            |
+--------------------------------------+----------------------------------------------------------+
| ``groundwater_age_kinetics.pqi``     | Tritium-3He, 14C, CFCs, SF6 age tracers                 |
+--------------------------------------+----------------------------------------------------------+
| ``sediment_diagenesis_kinetics.pqi`` | Multi-G OM, redox cascade, P/N cycling, methane          |
+--------------------------------------+----------------------------------------------------------+
| ``wetland_processing_kinetics.pqi``  | N/P removal, TSS, BOD, pathogens in treatment wetlands   |
+--------------------------------------+----------------------------------------------------------+
| ``tile_drainage_kinetics.pqi``       | NO3 leaching, P transport, snowmelt, controlled drainage |
+--------------------------------------+----------------------------------------------------------+
| ``pH_alkalinity_kinetics.pqi``       | Carbonate system, ALK sources/sinks, AMD, organic acids  |
+--------------------------------------+----------------------------------------------------------+

The kinetic templates use PHREEQC's RATES and KINETICS blocks with BASIC-language rate expressions. They complement the equilibrium templates by adding biological and biogeochemical processes.

.. note::

   **PHREEQC vs NATIVE_BGC_FLEX for biological processes:** PHREEQC is optimized for geochemical equilibrium calculations. For complex biological processes (phytoplankton dynamics, plant uptake), NATIVE_BGC_FLEX is generally more efficient and flexible. The PHREEQC kinetic templates are provided for users who need to couple biological processes with geochemical equilibrium in a single engine.


PHREEQC
^^^^^^^^^^^^^^^^

OpenWQ integrates the `PHREEQC <https://www.usgs.gov/software/phreeqc-version-3>`_ geochemical modeling engine through the PhreeqcRM library.
This enables advanced equilibrium and kinetic geochemical calculations as an alternative to the flexible BGC reaction networks.

PHREEQC is selected by setting the ``BIOGEOCHEMISTRY`` module to ``PHREEQC`` in the :doc:`Master configuration <4_1_1Master>`.


Overview
"""""""""

PHREEQC provides capabilities for:

* **Aqueous speciation**: Computing the distribution of dissolved species at chemical equilibrium
* **Mineral saturation**: Determining saturation indices and driving dissolution/precipitation
* **Surface complexation**: Modeling sorption onto mineral surfaces (e.g., iron oxides, clays)
* **Ion exchange**: Simulating cation exchange processes on soil surfaces
* **Kinetic reactions**: User-defined kinetic rate expressions (BASIC-language scripts in the .pqi file)
* **pH and pe calculations**: Computing solution pH and redox potential
* **Gas-phase equilibria**: Modeling gas dissolution and exsolution
* **Temperature-dependent reactions**: Equilibrium constants vary with temperature from the host model


Configuration
""""""""""""""

The PHREEQC module is configured through a JSON file referenced in the master configuration:

.. code-block:: json

    {
        "MODULE_NAME": "PHREEQC",
        "FILEPATH": "openwq_in/phreeqc_river.pqi",
        "DATABASE": "openwq_in/phreeqc.dat",
        "COMPONENT_H2O": true,
        "BGC_GENERAL_MOBILE_SPECIES": ["H", "O", "Charge", "Ca", "Mg", "Na"],
        "TEMPERATURE": {
            "RIVER_NETWORK_REACHES": "T"
        }
    }

Configuration fields:

+-----------------------------------+-----------+--------------------------------------------------------------------+
| Field                             | Type      | Description                                                        |
+===================================+===========+====================================================================+
| ``FILEPATH``                      | string    | Path to the PHREEQC input file (``.pqi``)                          |
+-----------------------------------+-----------+--------------------------------------------------------------------+
| ``DATABASE``                      | string    | Path to the PHREEQC thermodynamic database file                    |
+-----------------------------------+-----------+--------------------------------------------------------------------+
| ``COMPONENT_H2O``                 | bool      | Include water as a component (default: ``true``)                   |
+-----------------------------------+-----------+--------------------------------------------------------------------+
| ``BGC_GENERAL_MOBILE_SPECIES``    | array     | Names of chemical species subject to advective transport           |
+-----------------------------------+-----------+--------------------------------------------------------------------+
| ``TEMPERATURE``                   | object    | Temperature source variable name for each compartment              |
+-----------------------------------+-----------+--------------------------------------------------------------------+
| ``DIAGNOSTICS``                   | object    | Read-out components set from the speciation (pH, species molality) |
+-----------------------------------+-----------+--------------------------------------------------------------------+


PHREEQC input file (.pqi)
""""""""""""""""""""""""""

The PHREEQC input file defines the initial solution chemistry, mineral assemblages, exchange compositions,
and any kinetic reactions using standard PHREEQC syntax. Example::

    SOLUTION 1
        units     mol/kgw
        temp      10.0
        pH        7.0
        Ca        0.001
        Mg        0.0005
        Na        0.002
    END

Refer to the `PHREEQC documentation <https://www.usgs.gov/software/phreeqc-version-3>`_ for the complete input file syntax and keyword reference.


Thermodynamic database
"""""""""""""""""""""""

The thermodynamic database contains equilibrium constants and thermodynamic data for aqueous species, minerals, gases, and surface species. Several databases are available from USGS:

* ``phreeqc.dat`` -- General-purpose database (recommended starting point)
* ``wateq4f.dat`` -- Extended database with additional minerals and trace metals
* ``minteq.v4.dat`` -- MINTEQA2-compatible database
* ``llnl.dat`` -- Lawrence Livermore National Laboratory database (comprehensive)


Mobile species
"""""""""""""""

The ``BGC_GENERAL_MOBILE_SPECIES`` array specifies which PHREEQC components are subject to advective transport between compartment cells. Only mobile species are transported by the OpenWQ transport module; immobile species remain in their original grid cell.

Species are identified by their component name (string), which must match the names returned by PHREEQC's ``FindComponents()`` function. The component list can be inspected in the OpenWQ debug output when ``RUN_MODE_DEBUG`` is enabled in the master configuration.


Charge and water of the transported species
""""""""""""""""""""""""""""""""""""""""""""

PHREEQC adds the *elements* of a solute to a cell, never its charge. When OpenWQ writes the transported total of a
mobile component back into a PhreeqcRM cell, it therefore also changes the cell's ``Charge`` and its excess ``H``
and ``O`` by what the component carries in its aqueous species: the species made of that element plus H and O only,
weighted by their concentrations in the cell after the previous time step. Nitrate defined as ``Nit-`` carries a
charge of -1, and total ammonia carries the charge and the proton of its ``NH4+`` fraction. The carrier species of
each mobile component are printed at the first time step (``mobile component ... carries ...``). Written without
its charge, a transported anion is balanced by redox of the cell water: nitrate then acts as nitric acid and
consumes half a mole of water per mole, and every quantity held at a molality drifts with the water mass.


Renewal of the non-transported chemistry (``RENEWAL``)
""""""""""""""""""""""""""""""""""""""""""""""""""""""

Components that are not mobile (major ions, inorganic carbon, the charge balance that sets the alkalinity, the
excess H and O) stay in their cell and accumulate the effect of the reactions in it. A compartment can renew them
toward a reference solution of the ``.pqi`` file, which represents the replacement of the cell water by inflowing
water of that composition. In ``BIOGEOCHEMISTRY_CONFIGURATION``:

.. code-block:: json

    "RIVER_NETWORK_REACHES": {"SOLUTIONS": 4, "KINETICS": 3,
                              "RENEWAL": {"SOLUTION": 4, "TIME_SCALE": "tau_r"}}

``TIME_SCALE`` is either a number of seconds or the name of a ``CALCULATE_VALUES`` function of the ``.pqi`` file,
so it can be calibrated like any other ``.pqi`` constant. Before the mobile components are written, every component
of the cell relaxes toward the reference, ``c += (1 - exp(-dt/tau)) (c_ref - c)``; the mobile components are then
overwritten with their carried charge, H and O, so that only the non-transported part is renewed. Applied in
component space, the renewal conserves the charge and the water of the cell.

.. warning::

   Do not emulate a renewal or an acid/base flux with a ``KINETICS`` (or ``REACTION``) formula that carries a net
   charge, such as ``-formula H+ 1``. PHREEQC adds the elements of the formula only, so such a reaction changes the
   redox state of the water (it produces H2 or oxidizes the water), not the alkalinity.


Read-out components (``DIAGNOSTICS``)
"""""""""""""""""""""""""""""""""""""

OpenWQ outputs component totals. A property of the speciated solution, such as the pH or the concentration of
un-ionized ammonia, is output through a read-out component: a ``SOLUTION_MASTER_SPECIES`` of the ``.pqi`` file
listed in ``BGC_GENERAL_MOBILE_SPECIES`` (so that it is an OpenWQ output) and named in ``DIAGNOSTICS``:

.. code-block:: json

    "DIAGNOSTICS": {"PHX": "pH", "NHX": "Amm"}

After every ``RunCells``, in each cell that runs PHREEQC, ``"pH"`` sets the component to the pH, -log10 of the H+
activity (its mg/L then equal the pH, whatever its gram formula weight), and the name of an aqueous species sets it
to the molality of that species (output in mg/L of the component's formula weight). The value is exact at the end
of the time step. The component takes no part in the chemistry: OpenWQ writes it to PhreeqcRM as 0 before
``RunCells``, so it needs no ``KINETICS``. It must be nonzero in some ``SOLUTION`` of the ``.pqi`` file (e.g.
``Phx 1e-9``), otherwise PhreeqcRM does not list it as a component. Names are matched without regard to case; write
the keys upper-case, as the JSON reader upper-cases keys and values.

.. code-block:: none

    SOLUTION_MASTER_SPECIES
        Phx     Phx       0.0     Phx     1.0       # read-out: pH (mg/L = pH)
        Nhx     Nhx       0.0     Nhx     14.0067   # read-out: un-ionized NH3 (mg N/L)
    SOLUTION_SPECIES
        Phx = Phx
            -log_k   0.0
        Nhx = Nhx
            -log_k   0.0

.. warning::

   Do not output such properties with a ``KINETICS`` tracer relaxed toward the value (e.g.
   ``dm = (-LA("H+")/1000 - TOT("Phx")) * (1 - EXP(-TIME/600)) * TOT("water")``). A transported tracer restarts
   each step from the transported (and renewed) value, far from the target, so the integrator takes many small
   steps (in a 115-reach network such tracers took 88 % of the chemistry time), and the read-out keeps a fraction
   of the starting deficit and depends on the integration substeps.


Unit conversion (automatic)
""""""""""""""""""""""""""""

OpenWQ automatically handles concentration unit conversion between OpenWQ and PHREEQC:

+----------------+--------------------+------------------------------------------------+
| System         | Internal Units     | Notes                                          |
+================+====================+================================================+
| **OpenWQ**     | g/L (or mg/L)      | Mass stored in grams, conc = mass/volume       |
+----------------+--------------------+------------------------------------------------+
| **PHREEQC**    | mol/kgw            | Moles per kilogram water (PhreeqcRM default)   |
+----------------+--------------------+------------------------------------------------+

OpenWQ retrieves **Gram Formula Weights (GFW)** from PHREEQC for each chemical component during initialization and applies automatic conversion:

**Before PHREEQC reactions (OpenWQ → PHREEQC):**

.. code-block:: none

   conc_mol_kgw = conc_g_L / GFW

**After PHREEQC reactions (PHREEQC → OpenWQ):**

.. code-block:: none

   conc_g_L = conc_mol_kgw × GFW
   mass_g = conc_g_L × volume_L

**Example GFW values retrieved from PHREEQC:**

+----------------+------------------+
| Component      | GFW (g/mol)      |
+================+==================+
| Ca             | 40.08            |
+----------------+------------------+
| Mg             | 24.312           |
+----------------+------------------+
| Na             | 22.9898          |
+----------------+------------------+
| K              | 39.102           |
+----------------+------------------+
| Cl             | 35.453           |
+----------------+------------------+
| S (as SO4)     | 32.064           |
+----------------+------------------+
| C (as CO3)     | 12.0111          |
+----------------+------------------+
| N (as NO3)     | 14.0067          |
+----------------+------------------+

The GFW values are logged during initialization when ``RUN_MODE_DEBUG: true``.

.. note::

   When setting initial conditions in ``openWQ_config.json``, use **g/L** units.
   Example: ``0.04 g/L`` of Ca is automatically converted to ``0.04 / 40.08 = 0.000998 mol/kgw`` for PHREEQC.


Temperature coupling
"""""""""""""""""""""

PHREEQC reaction rates and equilibrium constants are temperature-dependent. The ``TEMPERATURE`` field maps each host-model compartment to a temperature data source variable name.

Temperature values are passed to PhreeqcRM at each time step for accurate geochemical calculations.
The variable name must match a variable exported by the host hydrological model.

.. note::

   **Automatic temperature unit conversion:** OpenWQ auto-detects if temperatures are in Kelvin (values > 100) and automatically converts to Celsius for PHREEQC. This allows direct use of host model temperature variables without manual conversion.

**Available temperature variables by host model:**

+----------------+---------------------------+------------------------------------------+
| Host Model     | Variable Name             | Description                              |
+================+===========================+==========================================+
| MIZUROUTE      | ``T``                     | Reach water temperature (°C)             |
+----------------+---------------------------+------------------------------------------+
| MIZUROUTE      | ``Tlake_K``               | Lake temperature (Kelvin)                |
+----------------+---------------------------+------------------------------------------+
| SUMMA          | ``Tair_K``                | Air temperature (Kelvin)                 |
+----------------+---------------------------+------------------------------------------+
| SUMMA          | ``Tsoil_K``               | Soil temperature (Kelvin)                |
+----------------+---------------------------+------------------------------------------+

Example configuration:

.. code-block:: json

    {
        "TEMPERATURE": {
            "RIVER_NETWORK_REACHES": "T",
            "LAKES": "Tlake_K"
        }
    }

An entry can also be an object, ``{"DEPENDENCY": "Tair_K", "LINEAR": [a, b], "MIN_C": -40}``. ``LINEAR`` sets the
temperature to ``a + b * variable`` (°C), e.g. a stream temperature estimated from the air temperature. Temperatures
below ``MIN_C`` (default 0 °C) are raised to it before they reach PHREEQC, because the database expressions are fitted
from 0 °C up. Lower ``MIN_C`` for compartments whose liquid water is below 0 °C (unfrozen water of frozen soil) when
the rate laws must see the host temperature, e.g. to reproduce a reaction network whose rates use ``theta^(T-20)``
with the unbounded soil temperature. Rate laws that use a gas solubility (e.g. O2 saturation) should then bound the
temperature of that solubility themselves:

.. code-block:: json

    {
        "TEMPERATURE": {
            "ILAYERVOLFRACWAT_SOIL": {"DEPENDENCY": "Tsoil_K", "MIN_C": -40},
            "RIVER_NETWORK_REACHES": {"DEPENDENCY": "Tair_K", "LINEAR": [7.6, 0.60]}
        }
    }


Initialization process
"""""""""""""""""""""""

During model initialization, the PHREEQC module performs the following steps:

1. **Grid calculation**: Computes the total number of grid cells across all compartments (``nxyz = nx * ny * nz``)
2. **PhreeqcRM creation**: Creates a PhreeqcRM instance with the computed grid size and the configured number of threads
3. **Database loading**: Loads the thermodynamic database file
4. **Input file execution**: Runs the PHREEQC input file to set up initial solution chemistry
5. **Component discovery**: Identifies all chemical components using ``FindComponents()``
6. **Verification**: Confirms that the number of discovered components matches the OpenWQ configuration


Parallel runs
"""""""""""""

PhreeqcRM solves the reaction cells (the cells of the compartments with a reaction block) in parallel: it splits them
into one block per thread, and each thread has its own PHREEQC instance. By default PhreeqcRM takes the
``USE_NUM_THREADS`` threads of the master file and OpenWQ's own loops (transport, sources, output) run on one thread:
in a PHREEQC run they are a small share of the time, and their threads only add overhead. ``PHREEQC_NUM_THREADS``
(``COMPUTATIONAL_SETTINGS``) sets the threads of PhreeqcRM explicitly, and OpenWQ's own loops then keep
``USE_NUM_THREADS``. The threads are never more than the reaction cells (PhreeqcRM refuses more). After each step
PhreeqcRM moves cells between the threads to even their load: a fraction ``PHREEQC_REBALANCE_FRACTION`` of the imbalance
(default 0.5), estimated from the time of each thread (``PHREEQC_REBALANCE_BY_CELL: false``, the default) or of each
cell (``true``, PhreeqcRM's own default, which misjudged the load with few cells per thread). These settings change the
speed only: a cell gives the same result on any thread, and the outputs are bitwise identical with any number of
threads.

In basins of 21 to 119 reaction cells (3-month EQ runs, Apple M-series in Docker), the PHREEQC step ran 2.5 to 3.5
times faster with 4 threads than with 1, and 4 to 5.4 times faster with 8. The rest of the time step (host models,
transport) is serial, so the wall time gains less, and with few reaction cells per thread the slowest cell sets the
time: where many simulations are needed (calibration), running several side by side on a few threads each uses the
cores better than one simulation on many.

Most of the time of PHREEQC goes to the integration of the KINETICS rates: the Runge-Kutta-Fehlberg scheme solves the
full speciation at each of its stages (about 7 equilibrium solves per cell and time step). The ``.pqi`` settings of the
integrator (``-tol``, ``-runge_kutta``, ``-cvode``) and of the equilibrium solver (``KNOBS``) did not make it faster in
these tests, and neither did calling PHREEQC less often than every host step without changing the pH and the
un-ionized ammonia of the reaches.

With the environment variable ``OPENWQ_PHREEQC_TIMING`` set, OpenWQ prints the time of the PHREEQC step, split into its
preparation, the PhreeqcRM calls and RunCells, every 1000 steps and at the end of the run (standard error).


Example PHREEQC input file
""""""""""""""""""""""""""""

A complete PHREEQC input file (``.pqi``) defines the geochemical system. Here is a more detailed example for river water quality modeling::

    # Example: River water geochemistry with carbonate equilibrium

    TITLE River carbonate system

    SOLUTION 1   River water - Initial composition
        units       mol/kgw
        temp        15.0
        pH          7.5
        pe          4.0      # Oxidizing conditions
        Ca          0.002    # Calcium
        Mg          0.001    # Magnesium
        Na          0.003    # Sodium
        K           0.0002   # Potassium
        Cl          0.002    # Chloride
        S(6)        0.001    # Sulfate as S
        C(4)        0.003    # Carbonate as C
        N(-3)       0.00001  # Ammonium as N
        N(5)        0.00005  # Nitrate as N
    END

    EQUILIBRIUM_PHASES 1
        Calcite     0.0      # Equilibrium with calcite (SI=0)
        CO2(g)     -3.5      # Atmospheric CO2
    END

    KINETICS 1
        # Example kinetic reaction: organic matter decomposition
        -formula  CH2O  -1  O2  -1  CO2  1  H2O  1
        -m0       0.001     # Initial moles
        -parms    0.01      # Rate constant (1/day)
    END

**Key PHREEQC blocks:**

* ``SOLUTION``: Defines initial water chemistry with concentrations and master species
* ``EQUILIBRIUM_PHASES``: Minerals and gases at chemical equilibrium
* ``KINETICS``: User-defined kinetic reactions with rate expressions
* ``EXCHANGE``: Cation exchange surfaces (e.g., clay minerals)
* ``SURFACE``: Surface complexation modeling (e.g., iron oxide adsorption)


Switching between NATIVE_BGC_FLEX and PHREEQC
"""""""""""""""""""""""""""""""""""""""""""""""

OpenWQ provides two biogeochemistry engines:

**NATIVE_BGC_FLEX** (default):

* User-defined kinetic expressions using the ExprTk library
* Fast computation, suitable for simple reaction networks
* Direct control over reaction equations and parameters
* No thermodynamic database required

**PHREEQC**:

* Full thermodynamic equilibrium calculations
* Comprehensive mineral/gas equilibria
* Built-in aqueous speciation
* Requires thermodynamic database (.dat file)
* More computationally intensive

To switch between engines, modify the ``BIOGEOCHEMISTRY`` field in the :doc:`Master configuration <4_1_1Master>`:

.. code-block:: json

    // For NATIVE_BGC_FLEX:
    "BIOGEOCHEMISTRY": "NATIVE_BGC_FLEX"

    // For PHREEQC:
    "BIOGEOCHEMISTRY": "PHREEQC"

When using PHREEQC, the biogeochemistry JSON file must contain the PHREEQC-specific configuration fields (``FILEPATH``, ``DATABASE``, ``BGC_GENERAL_MOBILE_SPECIES``) instead of the ``CYCLING_FRAMEWORKS`` structure used by NATIVE_BGC_FLEX.


Discovering PHREEQC component names
"""""""""""""""""""""""""""""""""""""

PHREEQC determines chemical components dynamically from the database and input file. To discover the available component names:

1. Set ``RUN_MODE_DEBUG: true`` in the master configuration
2. Run OpenWQ with an initial PHREEQC configuration
3. Check the console output for the component list from ``FindComponents()``

The component names used in ``BGC_GENERAL_MOBILE_SPECIES`` must match the names discovered by PHREEQC.

.. note::

   Species names are **case-insensitive** in OpenWQ. Both ``"Ca"`` and ``"CA"`` will match the PHREEQC component ``Ca``.


Complete PHREEQC Species Reference (phreeqc.dat)
""""""""""""""""""""""""""""""""""""""""""""""""""

The following tables list all chemical species supported by the standard ``phreeqc.dat`` thermodynamic database.

**Master Species (Elements)**

These are the primary elements that PHREEQC tracks as components. Use these element names in ``BGC_GENERAL_MOBILE_SPECIES``.

+----------------+------------------------------+--------------------+------------------+
| Element        | Description                  | Default Species    | GFW (g/mol)      |
+================+==============================+====================+==================+
| ``H``          | Hydrogen                     | H+                 | 1.008            |
+----------------+------------------------------+--------------------+------------------+
| ``O``          | Oxygen                       | H2O                | 16.0             |
+----------------+------------------------------+--------------------+------------------+
| ``Ca``         | Calcium                      | Ca+2               | 40.08            |
+----------------+------------------------------+--------------------+------------------+
| ``Mg``         | Magnesium                    | Mg+2               | 24.312           |
+----------------+------------------------------+--------------------+------------------+
| ``Na``         | Sodium                       | Na+                | 22.9898          |
+----------------+------------------------------+--------------------+------------------+
| ``K``          | Potassium                    | K+                 | 39.102           |
+----------------+------------------------------+--------------------+------------------+
| ``Fe``         | Iron                         | Fe+2               | 55.847           |
+----------------+------------------------------+--------------------+------------------+
| ``Mn``         | Manganese                    | Mn+2               | 54.938           |
+----------------+------------------------------+--------------------+------------------+
| ``Al``         | Aluminum                     | Al+3               | 26.9815          |
+----------------+------------------------------+--------------------+------------------+
| ``Ba``         | Barium                       | Ba+2               | 137.34           |
+----------------+------------------------------+--------------------+------------------+
| ``Sr``         | Strontium                    | Sr+2               | 87.62            |
+----------------+------------------------------+--------------------+------------------+
| ``Si``         | Silicon (silica)             | H4SiO4             | 28.0843          |
+----------------+------------------------------+--------------------+------------------+
| ``Cl``         | Chloride                     | Cl-                | 35.453           |
+----------------+------------------------------+--------------------+------------------+
| ``C``          | Carbon (inorganic)           | CO3-2              | 12.0111          |
+----------------+------------------------------+--------------------+------------------+
| ``S``          | Sulfur                       | SO4-2              | 32.064           |
+----------------+------------------------------+--------------------+------------------+
| ``N``          | Nitrogen                     | NO3-               | 14.0067          |
+----------------+------------------------------+--------------------+------------------+
| ``B``          | Boron                        | H3BO3              | 10.81            |
+----------------+------------------------------+--------------------+------------------+
| ``P``          | Phosphorus                   | PO4-3              | 30.9738          |
+----------------+------------------------------+--------------------+------------------+
| ``F``          | Fluoride                     | F-                 | 18.9984          |
+----------------+------------------------------+--------------------+------------------+
| ``Li``         | Lithium                      | Li+                | 6.939            |
+----------------+------------------------------+--------------------+------------------+
| ``Br``         | Bromide                      | Br-                | 79.904           |
+----------------+------------------------------+--------------------+------------------+
| ``Zn``         | Zinc                         | Zn+2               | 65.37            |
+----------------+------------------------------+--------------------+------------------+
| ``Cd``         | Cadmium                      | Cd+2               | 112.4            |
+----------------+------------------------------+--------------------+------------------+
| ``Pb``         | Lead                         | Pb+2               | 207.19           |
+----------------+------------------------------+--------------------+------------------+
| ``Cu``         | Copper                       | Cu+2               | 63.546           |
+----------------+------------------------------+--------------------+------------------+
| ``Charge``     | Electrical charge balance    | --                 | --               |
+----------------+------------------------------+--------------------+------------------+
| ``Alkalinity`` | Alkalinity (as CaCO3)        | CO3-2              | 50.05            |
+----------------+------------------------------+--------------------+------------------+

**Redox States**

For redox-sensitive elements, PHREEQC tracks multiple oxidation states:

+----------------+--------------------------------------------------+
| Element        | Available Redox States                           |
+================+==================================================+
| ``H``          | H(0) = H2, H(1) = H+                             |
+----------------+--------------------------------------------------+
| ``O``          | O(0) = O2, O(-2) = H2O                           |
+----------------+--------------------------------------------------+
| ``Fe``         | Fe(+2) = Fe+2, Fe(+3) = Fe+3                     |
+----------------+--------------------------------------------------+
| ``Mn``         | Mn(+2) = Mn+2, Mn(+3) = Mn+3                     |
+----------------+--------------------------------------------------+
| ``Cu``         | Cu(+1) = Cu+, Cu(+2) = Cu+2                      |
+----------------+--------------------------------------------------+
| ``C``          | C(+4) = CO3-2/HCO3-, C(-4) = CH4                 |
+----------------+--------------------------------------------------+
| ``S``          | S(6) = SO4-2, S(-2) = HS-/H2S                    |
+----------------+--------------------------------------------------+
| ``N``          | N(+5) = NO3-, N(+3) = NO2-, N(0) = N2, N(-3) = NH4+ |
+----------------+--------------------------------------------------+

**Mineral Phases (for EQUILIBRIUM_PHASES)**

Carbonate minerals:

* Calcite, Aragonite, Dolomite, Siderite, Rhodochrosite
* Strontianite, Witherite, Cerussite, Smithsonite, Otavite

Sulfate minerals:

* Gypsum, Anhydrite, Celestite, Barite, Anglesite
* Arcanite, Mirabilite, Thenardite, Epsomite, Melanterite

Silicate minerals:

* SiO2(a), Chalcedony, Quartz, Gibbsite, Kaolinite
* Albite, Anorthite, K-feldspar, K-mica, Illite
* Ca-Montmorillonite, Chlorite(14A), Talc, Chrysotile, Sepiolite

Iron/Manganese minerals:

* Hematite, Goethite, Fe(OH)3(a), Pyrite, FeS(ppt), Mackinawite
* Hausmannite, Manganite, Pyrochroite

Other minerals:

* Hydroxyapatite, Vivianite, Fluorite, Halite, Sylvite
* Sulfur, Sphalerite, Willemite, Alunite, Jarosite-K

**Gas Phases**

Available for equilibrium with aqueous solutions:

* CO2(g), O2(g), H2(g), N2(g), H2S(g), CH4(g), NH3(g), H2O(g)

Redox-uncoupled gas species (for independent gas equilibria):

* Hdg (H2), Oxg (O2), Mtg (CH4), Sg (H2S), Ntg (N2)


**Recommended Species for Common Applications**

+---------------------------+--------------------------------------------------+
| Application               | Recommended Mobile Species                       |
+===========================+==================================================+
| Major ion chemistry       | Ca, Mg, Na, K, Cl, S, C                          |
+---------------------------+--------------------------------------------------+
| Nutrient modeling         | N, P, C                                          |
+---------------------------+--------------------------------------------------+
| Trace metal transport     | Fe, Mn, Zn, Cu, Pb, Cd                           |
+---------------------------+--------------------------------------------------+
| Complete water quality    | Ca, Mg, Na, K, Cl, S, C, N, P, Si, Fe, Mn        |
+---------------------------+--------------------------------------------------+

.. warning::

    The species names in ``BGC_GENERAL_MOBILE_SPECIES`` must match valid component names found by PHREEQC. If a name is not found in the component list, OpenWQ will report a warning during initialization and skip that species.


Example test case
""""""""""""""""""

A complete PHREEQC test case is available in the ``test_case_phreeqc/`` directory of the mizuRoute-OpenWQ repository. It demonstrates:

* Configuration of a simple river network with geochemical reactions
* Initial conditions for Ca, Mg, and Na in ``mol/kgw``
* PHREEQC input file with solution chemistry definitions
* Transport using the pure advection module (``OPENWQ_NATIVE_TRANSP_DISS_ADV``)
* HDF5 output of chemical species concentrations


Best practices
"""""""""""""""

1. **Start simple**: Begin with a few species and simple equilibrium reactions, then add complexity
2. **Validate with PHREEQC standalone**: Test your .pqi file in standalone PHREEQC before coupling with OpenWQ
3. **Check convergence**: Monitor PhreeqcRM warnings in the log output for convergence issues
4. **Balance charges**: Ensure your solutions are electrically balanced to avoid numerical issues
5. **Match units**: PHREEQC uses mol/kgw internally; ensure input concentrations are converted appropriately


.. _phreeqc-process-overlap:

Process overlap with other OpenWQ modules
""""""""""""""""""""""""""""""""""""""""""

PHREEQC is a comprehensive geochemistry engine that natively handles several processes also available as standalone OpenWQ modules. Understanding these overlaps is critical to avoid double-counting.

**Sorption (PHREEQC vs. SORPTION_ISOTHERM module)**

.. warning::

   When PHREEQC is the active biogeochemistry engine, the ``SORPTION_ISOTHERM`` module **must** be set to ``NONE``. OpenWQ will abort with an error if both are active simultaneously.

PHREEQC natively handles sorption processes through:

* **Surface complexation** (``SURFACE`` keyword) — Dzombak & Morel diffuse double-layer model, CD-MUSIC
* **Ion exchange** (``EXCHANGE`` keyword) — Gaines-Thomas, Gapon, Vanselow conventions
* **Langmuir isotherms** — directly expressible as mass-action reactions with ``SURFACE_SPECIES``
* **Freundlich isotherms** — achievable via workaround approaches with ``-no_check`` / ``-mole_balance``

These are mechanistically more rigorous than the simplified Freundlich/Langmuir isotherms in the ``SORPTION_ISOTHERM`` module. To configure sorption when using PHREEQC, define ``SURFACE`` or ``EXCHANGE`` blocks in the ``.pqi`` input file rather than enabling the SI module.

**Transport (PHREEQC vs. TRANSPORT_DISSOLVED module)**

PHREEQC also supports 1D advection-dispersion via the ``TRANSPORT`` and ``ADVECTION`` keywords. However, the OpenWQ integration uses PHREEQC strictly as a **batch reaction engine** (cell-by-cell equilibration via ``RunCells()``). Spatial transport is handled by the OpenWQ ``TRANSPORT_DISSOLVED`` module, which operates on a separate derivative array.

.. note::

   Do **not** include ``TRANSPORT`` or ``ADVECTION`` keywords in the ``.pqi`` input file when using PHREEQC within OpenWQ. These keywords are processed during the ``RunFile()`` initialization call and may alter the initial solution state unpredictably. All spatial transport should be handled by the ``TRANSPORT_DISSOLVED`` module.

**Kinetic reactions (PHREEQC vs. NATIVE_BGC_FLEX)**

PHREEQC and NATIVE_BGC_FLEX are mutually exclusive — only one biogeochemistry engine runs per simulation. This is enforced in the code and poses no risk of double-counting.


TRANSPORT_DISSOLVED
~~~~~~~~~~~~~~~~~~~~

The Transport Dissolved file is a JSON file that configures how dissolved chemical species are transported with the water flux between model cells.

Module Options
"""""""""""""""

+----------------------------------+----------------------------------------------------------+
| ``MODULE_NAME``                  | Description                                              |
+==================================+==========================================================+
| ``OPENWQ_NATIVE_TD_ADVDISP``    | Advection + Dispersion transport                         |
+----------------------------------+----------------------------------------------------------+
| ``NATIVE_TD_ADV``               | Advection-only transport                                 |
+----------------------------------+----------------------------------------------------------+
| ``NONE``                         | No dissolved transport                                   |
+----------------------------------+----------------------------------------------------------+


Transport Configuration
""""""""""""""""""""""""

The ``TRANSPORT_CONFIGURATION`` key contains the dispersion parameters. These parameters are used only when the module is ``OPENWQ_NATIVE_TD_ADVDISP``.

+-----------------------------------+--------------------------------------------------------------+
| Key                               | Description                                                  |
+===================================+==============================================================+
| ``dispersion_x_m2/s``            | Dispersion coefficient in x direction [m2/s]                 |
+-----------------------------------+--------------------------------------------------------------+
| ``dispersion_y_m2/s``            | Dispersion coefficient in y direction [m2/s]                 |
+-----------------------------------+--------------------------------------------------------------+
| ``dispersion_z_m2/s``            | Dispersion coefficient in z direction [m2/s]                 |
+-----------------------------------+--------------------------------------------------------------+
| ``characteristic_length_m``      | Characteristic distance between cell centers [m]             |
+-----------------------------------+--------------------------------------------------------------+

The effective dispersion rate is computed as:

.. math::

    D_{eff} = \frac{D_{avg}}{L^2}

where :math:`D_{avg} = (D_x + D_y + D_z) / 3` and :math:`L` is the ``characteristic_length_m``.

.. note::

    The dispersion uses a Fickian approximation between cell pairs. The dispersive flux is proportional to the concentration difference between source and recipient cells, and is bidirectional (it can smooth concentration gradients in either direction regardless of flow).


Example (Advection + Dispersion)
"""""""""""""""""""""""""""""""""

.. code-block:: json

    {
        "MODULE_NAME": "OPENWQ_NATIVE_TD_ADVDISP",

        "TRANSPORT_CONFIGURATION": {
            "dispersion_x_m2/s": 0.5,
            "dispersion_y_m2/s": 0.5,
            "dispersion_z_m2/s": 0.1,
            "characteristic_length_m": 100.0
        }
    }


Example (Advection-only)
""""""""""""""""""""""""""

.. code-block:: json

    {
        "MODULE_NAME": "NATIVE_TD_ADV",

        "TRANSPORT_CONFIGURATION": {
            "dispersion_x_m2/s": 0.0,
            "dispersion_y_m2/s": 0.0,
            "dispersion_z_m2/s": 0.0,
            "characteristic_length_m": 100.0
        }
    }


LATERAL_EXCHANGE
~~~~~~~~~~~~~~~~~~~~

The Lateral Exchange module controls boundary mixing between adjacent compartments.
It simulates the diffusive exchange of dissolved chemical species across compartment interfaces (e.g., between surface water and soil layers).


Module Options
"""""""""""""""

+----------------------------------+----------------------------------------------------------+
| ``MODULE_NAME``                  | Description                                              |
+==================================+==========================================================+
| ``NATIVE_LE_BOUNDMIX``          | Boundary mixing between upper and lower compartments     |
+----------------------------------+----------------------------------------------------------+
| ``NONE``                         | No lateral exchange                                      |
+----------------------------------+----------------------------------------------------------+


Configuration
""""""""""""""

The ``CONFIGURATION`` key contains numbered entries, each defining an exchange interface between two compartments.

+-------------------------------+--------------------------------------------------------------+
| Key                           | Description                                                  |
+===============================+==============================================================+
| ``direction``                | Exchange direction: ``"x"``, ``"y"``, or ``"z"``             |
+-------------------------------+--------------------------------------------------------------+
| ``upper_compartment``        | Name of the upper compartment                                |
+-------------------------------+--------------------------------------------------------------+
| ``lower_compartment``        | Name of the lower compartment                                |
+-------------------------------+--------------------------------------------------------------+
| ``K_val``                    | Exchange coefficient [1/s]                                   |
+-------------------------------+--------------------------------------------------------------+

Multiple exchange interfaces can be defined by adding numbered entries (``"1"``, ``"2"``, etc.) under ``CONFIGURATION``.


Example
""""""""

.. code-block:: json

    {
        "MODULE_NAME": "NATIVE_LE_BOUNDMIX",
        "CONFIGURATION": {
            "1": {
                "direction": "z",
                "upper_compartment": "RUNOFF",
                "lower_compartment": "ILAYERVOLFRACWAT_SOIL",
                "K_val": 0.000000001
            }
        }
    }


TRANSPORT_SEDIMENTS
~~~~~~~~~~~~~~~~~~~~

The Transport Sediments module simulates soil erosion and sediment transport processes.
Two erosion models are available, both based on the HYPE (HYdrological Predictions for the Environment) framework.


Module Options
"""""""""""""""

+----------------------------------+----------------------------------------------------------+
| ``MODULE_NAME``                  | Description                                              |
+==================================+==========================================================+
| ``HYPE_MMF``                    | Morgan-Morgan-Finney erosion model                       |
+----------------------------------+----------------------------------------------------------+
| ``HYPE_HBVSED``                 | HBV-SED erosion model                                    |
+----------------------------------+----------------------------------------------------------+
| ``NONE``                         | No sediment transport                                    |
+----------------------------------+----------------------------------------------------------+

In the :doc:`Master configuration <4_1_1Master>`, the ``TRANSPORT_SEDIMENTS`` block also requires two compartment keys:

* ``SEDIMENT_COMPARTMENT`` — the compartment that **receives the external water flux (EWF)** driving erosion (i.e. where sediment is *mobilized*). Erosion only fires when a precipitation/runoff EWF is delivered into this compartment. In the SUMMA coupling, precipitation EWFs land in ``SCALARCANOPYWAT`` / ``ILAYERVOLFRACWAT_SNOW`` / ``RUNOFF`` (never the soil layer), so use ``RUNOFF``; in the mizuRoute coupling the lateral-runoff EWF is delivered to ``RIVER_NETWORK_REACHES``.
* ``TRANSPORT_COMPARTMENT`` — the compartment in which the suspended-sediment state (``sedmass``) lives, is routed between cells, and is written to the output. For SUMMA and mizuRoute this is the same compartment as ``SEDIMENT_COMPARTMENT`` (``RUNOFF`` and ``RIVER_NETWORK_REACHES`` respectively).

.. note::

   **Cell/reach area is required for physically-correct units.** The HYPE erosion
   formula expects precipitation as a *depth* (mm), while openWQ passes water as a
   *volume* (m³). The sediment module therefore looks up a dependency variable named
   ``cellArea_m2`` (published by the host coupling) to convert volume → depth and the
   resulting areal density (g/m²) → absolute mass (kg). The SUMMA coupling publishes
   the HRU area and the mizuRoute coupling the reach local-catchment area
   (``RPARAM``/``basArea``). If a coupling does not publish ``cellArea_m2``, the module
   falls back to the legacy volume-based scaling (magnitude will not be physical).


Common Configuration
"""""""""""""""""""""

Both models share a common JSON structure with the following blocks:

+-------------------------------+--------------------------------------------------------------+
| Key                           | Description                                                  |
+===============================+==============================================================+
| ``MODULE_NAME``              | ``"HYPE_MMF"`` or ``"HYPE_HBVSED"``                         |
+-------------------------------+--------------------------------------------------------------+
| ``CONFIGURATION``            | General settings (direction, inhibit compartment, format)    |
+-------------------------------+--------------------------------------------------------------+
| ``PARAMETER_DEFAULTS``       | Default values for erosion parameters                        |
+-------------------------------+--------------------------------------------------------------+
| ``PARAMETERS``               | Spatially distributed parameter overrides per cell           |
+-------------------------------+--------------------------------------------------------------+

CONFIGURATION
..............

+--------------------------------------+--------------------------------------------------------------+
| ``direction``                        | Erosion direction: ``"x"``, ``"y"``, or ``"z"``              |
+--------------------------------------+--------------------------------------------------------------+
| ``EROSION_INHIBIT_COMPARTMENT``      | Compartment whose stored water (e.g. snow) inhibits erosion  |
|                                      | when non-zero. Use ``"NONE"`` to disable it (required for    |
|                                      | river-routing hosts such as mizuRoute).                      |
+--------------------------------------+--------------------------------------------------------------+
| ``Data_Format``                      | ``"JSON"`` or ``"ASCII"`` for parameter input                |
+--------------------------------------+--------------------------------------------------------------+

.. note::

   **Sediment routing is flow-proportional.** Suspended sediment (``sedmass``) is
   advected from a cell to its downstream cell by the fraction of the cell's water
   that leaves each step — ``frac = Qout·dt / (cell water volume)`` (capped at 1) —
   i.e. residence-time-limited transport, and it is flushed out of the domain at the
   outlet (recipient ``-1``). ``frac == 1`` recovers a full per-step flush (e.g. the
   SUMMA surface-runoff compartment). This replaces the earlier scheme that moved all
   sediment every step regardless of flow, which left the routed transport undamped.

   **Sorbed species ride the sediment.** When the ``SORPTION_ISOTHERM`` module is
   active, the sorbed partner species (e.g. ``PP``) are co-advected at the SAME
   fraction as the sediment, through the dedicated derivative channel
   ``d_chemass_dt_transp_part`` (debug output ``d_output_dt_transport_part``),
   while dissolved species keep the water-driven channel
   ``d_chemass_dt_transp_diss``. Takes are capped at the cell's live mass balance,
   so concurrent sinks cannot overdraw a pool.

   **Debug outputs.** With ``RUN_MODE_DEBUG: true`` and ``EXPORT_SEDIMENT: true``,
   the sediment derivative channels are exported alongside the sediment state
   (HDF5): ``<COMPARTMENT>@Sediment-d_output_sed_mobilized.h5`` (erosion source)
   and ``<COMPARTMENT>@Sediment-d_output_sed_transport.h5`` (routing), and the
   results-report scripts plot them automatically as
   *dM/dt mobilized (erosion)* and *dM/dt transport (routing)*.


HYPE_MMF
^^^^^^^^^

The Morgan-Morgan-Finney (MMF) model computes soil detachment and sediment transport using soil erodibility, rainfall kinetic energy, and ground cover.

+------------------------------+--------------------------------------------------------------+
| Parameter                    | Description                                                  |
+==============================+==============================================================+
| ``COHESION``                | Soil cohesion                                                |
+------------------------------+--------------------------------------------------------------+
| ``ERODIBILITY``             | Soil erodibility factor                                      |
+------------------------------+--------------------------------------------------------------+
| ``SREROEXP``                | Surface runoff erosion exponent                              |
+------------------------------+--------------------------------------------------------------+
| ``CROPCOVER``               | Crop cover factor [0-1]                                      |
+------------------------------+--------------------------------------------------------------+
| ``GROUNDCOVER``             | Ground cover factor [0-1]                                    |
+------------------------------+--------------------------------------------------------------+
| ``SLOPE``                   | Terrain slope                                                |
+------------------------------+--------------------------------------------------------------+
| ``TRANSPORT_FACTOR_1``      | Sediment transport capacity factor 1                         |
+------------------------------+--------------------------------------------------------------+
| ``TRANSPORT_FACTOR_2``      | Sediment transport capacity factor 2                         |
+------------------------------+--------------------------------------------------------------+


HYPE_HBVSED
^^^^^^^^^^^^^

The HBV-SED model uses a simpler erosion formulation based on precipitation intensity, soil erodibility, and slope characteristics.

+---------------------------------------------+--------------------------------------------------------------+
| Parameter                                   | Description                                                  |
+=============================================+==============================================================+
| ``SLOPE``                                  | Terrain slope                                                |
+---------------------------------------------+--------------------------------------------------------------+
| ``EROSION_INDEX``                          | Erosion index                                                |
+---------------------------------------------+--------------------------------------------------------------+
| ``SOIL_EROSION_FACTOR_LAND_DEPENDENCE``    | Soil erosion factor (land use dependence)                    |
+---------------------------------------------+--------------------------------------------------------------+
| ``SOIL_EROSION_FACTOR_SOIL_DEPENDENCE``    | Soil erosion factor (soil type dependence)                   |
+---------------------------------------------+--------------------------------------------------------------+
| ``SLOPE_EROSION_FACTOR_EXPONENT``          | Slope erosion factor exponent                                |
+---------------------------------------------+--------------------------------------------------------------+
| ``PRECIP_EROSION_FACTOR_EXPONENT``         | Precipitation erosion factor exponent                        |
+---------------------------------------------+--------------------------------------------------------------+
| ``PARAM_SCALING_EROSION_INDEX``            | Scaling parameter for erosion index                          |
+---------------------------------------------+--------------------------------------------------------------+

The HYPE_HBVSED model also accepts a ``MONTHLY_EROSION_FACTOR`` array (12 values, January--December) that adjusts the erosion rate seasonally. The factor is applied as ``erodmonth = 1.0 + MONTHLY_EROSION_FACTOR[month]``.


Spatially Distributed Parameters
""""""""""""""""""""""""""""""""""

Under the ``PARAMETERS`` key, each parameter can be overridden for specific cells.
Default values from ``PARAMETER_DEFAULTS`` are used for any cells not listed.

The format for each parameter block is:

.. code-block:: json

    "PARAMETER_NAME": {
        "0": ["IX", "IY", "IZ", "VALUE"],
        "1": [13, 1, 1, 0.094],
        "2": [19, 1, 1, 0.418]
    }

Row ``"0"`` is the header, and subsequent numbered rows provide cell-specific values.


Example (HYPE_HBVSED)
"""""""""""""""""""""""

.. code-block:: json

    {
        "MODULE_NAME": "HYPE_HBVSED",
        "CONFIGURATION": {
            "direction": "z",
            "EROSION_INHIBIT_COMPARTMENT": "ILAYERVOLFRACWAT_SNOW",
            "DATA_FORMAT": "JSON"
        },
        "PARAMETER_DEFAULTS": {
            "SLOPE": 0.4,
            "EROSION_INDEX": 0.4,
            "SOIL_EROSION_FACTOR_LAND_DEPENDENCE": 0.4,
            "SOIL_EROSION_FACTOR_SOIL_DEPENDENCE": 0.4,
            "SLOPE_EROSION_FACTOR_EXPONENT": 1.5,
            "PRECIP_EROSION_FACTOR_EXPONENT": 1.5,
            "PARAM_SCALING_EROSION_INDEX": 0.5
        },
        "MONTHLY_EROSION_FACTOR": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                                    0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        "PARAMETERS": {
            "SLOPE": {
                "0": ["IX", "IY", "IZ", "VALUE"],
                "1": [13, 1, 1, 0.094],
                "2": [19, 1, 1, 0.418]
            }
        }
    }

The example above is for the SUMMA coupling, where erosion is snow-inhibited
(``EROSION_INHIBIT_COMPARTMENT`` = ``ILAYERVOLFRACWAT_SNOW``) and the sediment
compartment is ``RUNOFF``. For a **river-routing coupling (mizuRoute)**, set the
sediment/transport compartment to ``RIVER_NETWORK_REACHES`` (in the master file) and
disable the snow inhibition with ``"EROSION_INHIBIT_COMPARTMENT": "NONE"``:

.. code-block:: json

    {
        "MODULE_NAME": "HYPE_HBVSED",
        "CONFIGURATION": {
            "direction": "z",
            "EROSION_INHIBIT_COMPARTMENT": "NONE",
            "DATA_FORMAT": "JSON"
        },
        "PARAMETER_DEFAULTS": {
            "SLOPE": 0.4,
            "EROSION_INDEX": 0.4,
            "SOIL_EROSION_FACTOR_LAND_DEPENDENCE": 0.4,
            "SOIL_EROSION_FACTOR_SOIL_DEPENDENCE": 0.4,
            "SLOPE_EROSION_FACTOR_EXPONENT": 1.5,
            "PRECIP_EROSION_FACTOR_EXPONENT": 1.5,
            "PARAM_SCALING_EROSION_INDEX": 0.5
        },
        "MONTHLY_EROSION_FACTOR": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                                    0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        "PARAMETERS": {
            "SLOPE": {
                "0": ["IX", "IY", "IZ", "VALUE"],
                "1": ["ALL", 1, 1, 0.4]
            }
        }
    }


Example (HYPE_MMF)
"""""""""""""""""""

.. code-block:: json

    {
        "MODULE_NAME": "HYPE_MMF",
        "CONFIGURATION": {
            "direction": "z",
            "EROSION_INHIBIT_COMPARTMENT": "ILAYERVOLFRACWAT_SNOW",
            "DATA_FORMAT": "JSON"
        },
        "PARAMETER_DEFAULTS": {
            "COHESION": 7.5,
            "ERODIBILITY": 2.0,
            "SREROEXP": 1.2,
            "CROPCOVER": 0.5,
            "GROUNDCOVER": 0.5,
            "SLOPE": 0.4,
            "TRANSPORT_FACTOR_1": 0.2,
            "TRANSPORT_FACTOR_2": 0.5
        },
        "PARAMETERS": {
            "COHESION": {
                "0": ["IX", "IY", "IZ", "VALUE"],
                "1": ["ALL", 1, 1, 7.5]
            }
        }
    }


SORPTION_ISOTHERM
~~~~~~~~~~~~~~~~~~~~

The Sorption Isotherm module partitions chemical mass between a dissolved and a sorbed phase using a **species-pair scheme**: every sorbable (dissolved) species is paired with an explicit *sorbed partner species* (e.g. ``PO4-P_sol`` |rarrow| ``PP``), and both are regular chemical species of the active biogeochemistry template. The isotherm shifts mass between the two, BGC-style, at a user-defined kinetic rate — so the sorbed phase is stored, output, and mass-balanced like any other species, and it is **transported with the sediment** by the ``TRANSPORT_SEDIMENTS`` module rather than with the water.

.. |rarrow| unicode:: U+2192

.. warning::

   This module is designed for use with **NATIVE_BGC_FLEX** as the biogeochemistry engine. When using **PHREEQC**, set ``SORPTION_ISOTHERM`` to ``NONE`` and configure sorption via PHREEQC's ``SURFACE`` or ``EXCHANGE`` blocks in the ``.pqi`` file instead. See :ref:`phreeqc-process-overlap` for details.

Module Options
"""""""""""""""

+----------------------------------+----------------------------------------------------------+
| ``MODULE_NAME``                  | Description                                              |
+==================================+==========================================================+
| ``FREUNDLICH``                  | Freundlich nonlinear sorption isotherm                   |
+----------------------------------+----------------------------------------------------------+
| ``LANGMUIR``                    | Langmuir sorption isotherm (finite binding sites)        |
+----------------------------------+----------------------------------------------------------+
| ``NONE``                         | No sorption                                              |
+----------------------------------+----------------------------------------------------------+


Soil Properties
""""""""""""""""

Both isotherm models require soil/medium properties, specified under the ``SOIL_PROPERTIES`` key:

+-----------------------------------+--------------------------------------------------------------+
| Key                               | Description                                                  |
+===================================+==============================================================+
| ``bulk_density_kg/m3``           | Bulk density of the soil/medium [kg/m3]                      |
+-----------------------------------+--------------------------------------------------------------+
| ``layer_thickness_m``            | Representative layer thickness [m]                           |
+-----------------------------------+--------------------------------------------------------------+


Parameter Database and Species Pairs
"""""""""""""""""""""""""""""""""""""

The per-species isotherm parameters live in a standalone, user-editable database file
(``SI_param_database.json``), pointed to by ``SI_PARAMETER_DATABASE_FILEPATH`` in the SI
module JSON. The database is independent of the BGC (model_CH) templates and is copied
into the run's ``openwq_in/`` folder at configuration time. It contains:

* ``SORBABLE_SPECIES`` — the list of dissolved species that can sorb;
* one block per species with its ``SORBED_SPECIES`` partner name and the parameter
  sub-blocks for each isotherm (``LANGMUIR`` and ``FREUNDLICH``).

A pair activates only when **both** names exist in the active biogeochemistry template's
``CHEMICAL_SPECIES`` list; otherwise the pair is skipped with a log message (a
comprehensive database is therefore safe to ship). The shipped BGC templates are
pair-complete: they include the sorbed partners (``PP``, ``NH4-N_sorbed``,
``Cu_part``, …) for every sorbable species they define.

.. important::

   The sorbed partner species is **particle-bound**: it must NOT be listed in
   ``BGC_GENERAL_MOBILE_SPECIES`` (openWQ warns at startup if it is). It does not
   advect with water — instead the ``TRANSPORT_SEDIMENTS`` module co-advects it
   with the suspended sediment at the sediment transport fraction: x% of ``sedmass``
   moved |rarrow2| x% of the sorbed species moved (per flux, at the source cell).

.. |rarrow2| unicode:: U+21D2

.. note::

   Some templates also model sorption with their own BGC expressions (e.g. HYPE's
   ``SP``/``PP`` dynamics, or ``SORPTION``/``DESORPTION`` transformations to
   ``PART_P``). Enabling the SI module on top of such a template runs two sorption
   formulations at once — disable one of them.


FREUNDLICH
^^^^^^^^^^^

The Freundlich isotherm models nonlinear sorption:

.. math::

    q = K_{fr} \cdot C^{N_{fr}}

where :math:`q` is the sorbed concentration [mg/kg], :math:`C` is the dissolved concentration [mg/L], :math:`K_{fr}` is the Freundlich coefficient, and :math:`N_{fr}` is the Freundlich exponent.

+-----------------------------------+--------------------------------------------------------------+
| Key                               | Description                                                  |
+===================================+==============================================================+
| ``Kfr``                          | Freundlich coefficient [mg/kg / (mg/L)^Nfr]                 |
+-----------------------------------+--------------------------------------------------------------+
| ``Nfr``                          | Freundlich exponent [-] (1.0 = linear)                       |
+-----------------------------------+--------------------------------------------------------------+
| ``Kadsdes_1/s``                  | Kinetic adsorption/desorption rate [1/s]                     |
+-----------------------------------+--------------------------------------------------------------+

The equilibrium dissolved concentration is found via Newton-Raphson iteration on the mass conservation equation:

.. math::

    C_{eq} \cdot V + K_{fr} \cdot C_{eq}^{N_{fr}} \cdot \rho \cdot L = m_{total}


LANGMUIR
^^^^^^^^^

The Langmuir isotherm models sorption with a finite number of binding sites:

.. math::

    q = \frac{q_{max} \cdot K_L \cdot C}{1 + K_L \cdot C}

where :math:`q_{max}` is the maximum adsorption capacity [mg/kg] and :math:`K_L` is the Langmuir equilibrium constant [L/mg].

+-----------------------------------+--------------------------------------------------------------+
| Key                               | Description                                                  |
+===================================+==============================================================+
| ``qmax_mg/kg``                   | Maximum adsorption capacity [mg/kg_soil]                     |
+-----------------------------------+--------------------------------------------------------------+
| ``KL_L/mg``                      | Langmuir equilibrium constant [L/mg]                         |
+-----------------------------------+--------------------------------------------------------------+
| ``Kadsdes_1/s``                  | Kinetic adsorption/desorption rate [1/s]                     |
+-----------------------------------+--------------------------------------------------------------+

The equilibrium dissolved concentration is found analytically via the quadratic formula from mass conservation.


Kinetic Approach
"""""""""""""""""

Both models use a kinetic adsorption/desorption approach. The mass flux from dissolved to sorbed phase is:

.. math::

    \Delta q = (q_{eq} - q_{current}) \cdot (1 - e^{-K_{adsdes} \cdot \Delta t})

.. math::

    F_{sorption} = \Delta q \cdot \rho \cdot L

where :math:`q_{eq}` is the equilibrium sorbed concentration from the isotherm, :math:`q_{current}` is the current sorbed concentration **read from the real sorbed-partner pool**, :math:`K_{adsdes}` is the kinetic rate, and :math:`\Delta t` is the timestep. The flux is applied as a paired shift through the dedicated sorption derivative channel ``d_chemass_dt_sorpt`` (dissolved ``-=`` flux, sorbed partner ``+=`` flux), so it is conservative by construction and appears in the per-process debug output ``d_output_dt_sorption``. The solid-phase mass basis uses the host coupling's cell area (``cellArea_m2`` dependency; 1 m² fallback).


Example (module file)
""""""""""""""""""""""

.. code-block:: json

    {
        "MODULE_NAME": "LANGMUIR",
        "SOIL_PROPERTIES": {
            "bulk_density_kg/m3": 1500.0,
            "layer_thickness_m": 1.0
        },
        "SI_PARAMETER_DATABASE_FILEPATH": "openwq_in/SI_param_database.json"
    }


Example (parameter database excerpt)
"""""""""""""""""""""""""""""""""""""

.. code-block:: json

    {
        "SORBABLE_SPECIES": ["PO4-P_sol", "NH4-N"],

        "PO4-P_sol": {
            "SORBED_SPECIES": "PP",
            "LANGMUIR":   {"qmax_mg/kg": 500.0, "KL_L/mg": 0.03, "Kadsdes_1/s": 0.002},
            "FREUNDLICH": {"Kfr": 50.0, "Nfr": 0.6, "Kadsdes_1/s": 0.001}
        },
        "NH4-N": {
            "SORBED_SPECIES": "NH4-N_sorbed",
            "LANGMUIR":   {"qmax_mg/kg": 200.0, "KL_L/mg": 0.02, "Kadsdes_1/s": 0.002},
            "FREUNDLICH": {"Kfr": 8.0, "Nfr": 0.8, "Kadsdes_1/s": 0.001}
        }
    }


Example (No sorption)
""""""""""""""""""""""

.. code-block:: json

    {
        "MODULE_NAME": "NONE"
    }


|

The JSON file supports C/C++ syntax for comments: single-line comment (``//``) or comment blocks (``/*`` and ``*/``).
