# Exhaust mixing and heat recovery | Software v2.0.0

Reproduction of the two-site calculations, measured-temperature comparison and heat-pump scenarios. Unzip and work from the folder containing run.py.

## Reproduction
Use Python 3.12 from this directory. Install with python -m pip install -r requirements.txt, then run python run.py or open PCU_v6.ipynb there. The notebook invokes adjacent scripts. The scripts regenerate plot PDFs here. A complete run replaces derived CSVs and notebook output. To work offline without the raw files, run notebook cells in sequence except the Zenodo rebuild. The supplied blocks.csv and pairs.csv support that route.

1. analysis.py uses inputs.csv (Sarikaya et al., 2025, Table 1, DOI 10.1038/s41598-025-11048-0), with a fixed random seed. It computes curves, stress, partition, fixed and certificate tables.
2. design.py enumerates partitions and checks entropy integration. Labels in design.csv and partition.csv follow the order of the corresponding site in inputs.csv.
3. pump.py calculates power, COP and evaporator offsets. H and W are in watts, temp is condensing temperature in degrees Celsius and d is in kelvin.
4. measured.py reads four temperature and power CSV files from the AAU_DIR environment directory, Downloads or AAU_v5/. Missing files are fetched from Zenodo. Aalborg.py contains the record checksums. The sensor mapping comes from Measurement_points_temperature_1.jpg in Measurement_visualization.zip. Two digits in the mapping denote module followed by channel. No velocity values are used as flows.
5. figures.py creates Control.pdf and Measured.pdf. verify.py compares the two weighting schemes, checks the fixed choice across loads and independently verifies the compressor penalty identity.
6. In blocks.csv, front and back columns are face means in degrees Celsius. Each block occurs twice, once per weighting. M_K and J_K2 are normalized by effectiveness times total heat capacity rate. gain1 through gain15 give the corresponding normalized reduction in J. Bits 0 through 3 select racks 2 through 5. Rack 6 stays in the complementary set. In pairs.csv, winner is the same mask and rack5 is the fractional gain for mask 8.

## Attribution
Code is under MIT. Version 2.0.0 replaces the earlier benchmark with the measured AAU analysis, sensor sensitivity and compressor calculations. The input data retain their original terms.

Derived temperature summaries (blocks.csv, pairs.csv and the temperature figure) use Melgaard, Juul, Nielsen and Jensen, A Danish high-resolution dataset for a server room, version 5, https://doi.org/10.5281/zenodo.21262042, CC BY 4.0, https://creativecommons.org/licenses/by/4.0/. Changes include channel selection, averaging, ranking and aggregation. The original data and manuscript are outside the software license.
