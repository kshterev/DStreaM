# Import and reproducibility

Original archive: DStreaM_paper_suplementary_materials.zip, MD5 4da4b269ed3471aa3b08880fbcfb3dab, [Zenodo record 18331392](https://zenodo.org/records/18331392).

The compressed CSV manifest `original_manifest.csv.gz` lists all 2792 original regular files, their SHA-256 hashes, intended destinations and import actions. Decompress with `gzip -dc Documentation/original_manifest.csv.gz` if desired. The release builder reads it directly. The four data ZIPs retain original file bytes, not regenerated outputs. Original deposited software/data are not modified.

The restricted third-party stringConv.h was omitted; integer conversions use std::to_string. Original executables and local IDE scripts are not included. Portable Makefiles avoid mandatory AVX2 and static linking. Author-approved numerical corrections are described in CHANGELOG.md. Gmsh is an external dependency, not included or relicensed.

Historical MATLAB/Python plotting programs may require path adjustments and additional archived data. Original timing measurements are not performance guarantees on other systems.
