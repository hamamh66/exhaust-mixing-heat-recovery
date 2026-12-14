# Exhaust mixing and heat recovery | Software v3.1.0

Reproduction of the two-site calculations, measured-temperature comparison and heat-pump scenarios. Unzip and work from the folder containing run.py.

## Reproduction
Use Python 3.12 from this directory. Install with python -m pip install -r requirements.txt, then run python run.py or open PCU_v8.ipynb there. The notebook invokes adjacent scripts. The scripts regenerate plot PDFs here. A complete run replaces derived CSVs and notebook output. To work offline without the raw files, run notebook cells in sequence except measured.py and velocity.py. The supplied blocks.csv and pairs.csv support that route.

1. analysis.py uses inputs.csv (Sarikaya et al., 2025, Table 1, DOI 10.1038/s41598-025-11048-0), with a fixed random seed. It computes curves, stress, partition, fixed and certificate tables.
2. design.py enumerates partitions and checks entropy integration. Labels in design.csv and partition.csv follow the order of the corresponding site in inputs.csv.
3. pump.py calculates power, COP and evaporator offsets. H and W are in watts, temp is condensing temperature in degrees Celsius and d is in kelvin.
4. measured.py reads four temperature and power CSV files from the AAU_DIR environment directory, Downloads or AAU_v5/. Missing files are fetched from Zenodo. Aalborg.py contains the record checksums. The sensor mapping comes from Measurement_points_temperature_1.jpg in Measurement_visualization.zip. Two digits in the mapping denote module followed by channel. No velocity values are used as flows.
5. figures.py creates Control.pdf and Measured.pdf. verify.py compares the two weighting schemes, checks the fixed choice across loads and independently verifies the compressor penalty identity.
6. In blocks.csv, front and back columns are face means in degrees Celsius. Each block occurs twice, once per weighting. M_K and J_K2 are normalized by effectiveness times total heat capacity rate. gain1 through gain15 give the corresponding normalized reduction in J. Bits 0 through 3 select racks 2 through 5. Rack 6 stays in the complementary set. In pairs.csv, winner is the same mask and rack5 is the fractional gain for mask 8.

## Attribution
Code is under MIT. Version 3.0.0 replaces the earlier benchmark with the measured AAU analysis, sensor sensitivity and compressor calculations. The input data retain their original terms.

Derived temperature summaries (blocks.csv, pairs.csv and the temperature figure) use Melgaard, Juul, Nielsen and Jensen, A Danish high-resolution dataset for a server room, version 5, https://doi.org/10.5281/zenodo.21262042, CC BY 4.0, https://creativecommons.org/licenses/by/4.0/. Changes include channel selection, averaging, ranking and aggregation. The original data and manuscript are outside the software license.

survey.py reads blocks.csv and inputs.csv and writes survey.csv: area- and peak-optimal rack splits per load, avoided fractions, single-block survey decisions and the per-block distance to a tie (Proposition 3) for isolating rack 5.

Version 3 adds survey.py, velocity.py and retrofit.py. Run the scripts through run.py to maintain dependencies. Verify the shipped SHA256SUMS before rebuilding. Raw temperature and speed files are not redistributed. Derived survey and velocity summaries use the same CC BY 4.0 source identified above. The point-speed ports 9, 10, 11, 8 and 16 are shown in Measurement_points_velocity_2.jpg. They do not measure the five rack flows.

velocity.csv counts aligned blocks and summarizes front speeds. shares.csv records imposed rack flow factors and integrated rankings. thresholds.csv compares separate and common returns. roots.csv records the two-branch solutions. In retrofit.csv the mask indicates the best split even when net_W is negative, and chosen_W retains the common return if better. A mask is a binary integer with its least significant bit for the first input and the last input fixed outside group one. Use rack order 2 to 6 at AAU and inputs.csv position order at PSNC. UA_fraction and share refer to group one. All pressures are in Pa and power is in W. fixed_duty.csv holds the two 500 W layouts constant. fixed_grid.csv searches the five-duty designs. bounds.csv encloses the continuous best split, excluding the no-change option. Net.pdf is the net-power figure. Efficiency, duct geometry and heat-pump parameters are scenarios.

Version 3.1 adds bound.py, which evaluates the closed-form screen for the compressor saving of any collector partition against every heat-pump scenario in pump.csv and writes bound.csv. Scripts from the superseded synthetic benchmark were removed from the repository; they remain available in the earlier tagged releases.
