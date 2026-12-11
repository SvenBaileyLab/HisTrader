# Software installation

`environment.yml` lists every program used by the protocol, including
HisTrader 1.1.0 from PyPI. Create the environment from the project folder:

```bash
bash scripts/00_setup/01_create_environment.sh
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate Histrader
```

or, without the helper script:

```bash
mamba env create --file scripts/00_setup/environment.yml
conda activate Histrader
```

If the `Histrader` environment already exists, update it instead:

```bash
mamba env update --name Histrader --file scripts/00_setup/environment.yml --prune
```

Check that the key programs run:

```bash
python -m histrader --help
macs2 --version
bedtools --version
sea --version
nextflow -version
```

The SRA Toolkit, used only to download the example data, is installed in a
separate environment (see the main README).
