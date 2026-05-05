# iqtree ascbias

A Python script for removing invariant sites from PHYLIP alignments before running IQ-TREE with `+ASC` models.

Japanese documentation: [README.md](README.md)

## Motivation

When running IQ-TREE with an ascertainment bias correction model such as `-m GTR+ASC`, invariant sites must be removed from the input alignment before analysis.

The Python script from [`raxml_ascbias`](https://github.com/btmartin721/raxml_ascbias) is commonly used for RAxML-oriented workflows, but its treatment of invariant sites can leave sites that IQ-TREE still regards as invariant. `iqtree_ascbias.py` is intended as a preprocessing script for IQ-TREE.

## Invariant Site Definition

For each site, this script removes the site when at least one nucleotide state can explain all observed taxa at that site.

IUPAC ambiguity codes are treated as sets of possible nucleotides.

| Character                                        | Treatment                                             |
| ------------------------------------------------ | ----------------------------------------------------- |
| `A`, `C`, `G`, `T`                               | Standard nucleotide states                            |
| `U`                                              | Treated as `T`                                        |
| `R`, `Y`, `S`, `W`, `K`, `M`, `B`, `D`, `H`, `V` | IUPAC ambiguity codes                                 |
| `N`, `X`, `.`, `~`, `!`, `O`, `?`, `-`           | Missing data; ignored during the invariant-site check |

Examples:

| Site    | Result                                                                               |
| ------- | ------------------------------------------------------------------------------------ |
| `A A A` | Invariant                                                                            |
| `A R A` | Invariant, because `R` is `A/G`, all samples can be explained by the common state A. |
| `A R G` | Variable, because no common base across all samples.                                 |
| `A C G` | Variable                                                                             |
| `N ? -` | Treated as invariant because no nucleotide state is observed                         |

## Requirements

- Python 3.10 or later
- No external Python packages

## Supported Input

- Sequential PHYLIP format (Assuming the output of [vcf2phylip.py](https://github.com/edgardomortiz/vcf2phylip))
- First line: `<number_of_taxa> <number_of_sites>`
- Taxon rows: `taxon_name sequence`
- Wrapped sequence lines are accepted until the declared number of sites is reached

Interleaved PHYLIP is not targeted by the current implementation.

## Usage

```bash
python3 iqtree_ascbias.py -i input.phy -o output.ascbias.phy
```

Use verbose logging:

```bash
python3 iqtree_ascbias.py -i input.phy -o output.ascbias.phy -v
```

Also write logs to a file:

```bash
python3 iqtree_ascbias.py \
  -i input.phy \
  -o output.ascbias.phy \
  -v \
  --log-file output.ascbias.log
```

## Options

| Option            | Description                                          |
| ----------------- | ---------------------------------------------------- |
| `-i`, `--input`   | Input PHYLIP file. Required                          |
| `-o`, `--output`  | Output PHYLIP file. Required                         |
| `-v`, `--verbose` | Increase logging verbosity. Use `-vv` for debug logs |
| `-q`, `--quiet`   | Log only errors                                      |
| `--log-file`      | Write logs to this file in addition to stderr        |

## Output

The output is a PHYLIP alignment with invariant sites removed. The site count in the PHYLIP header is updated to the number of retained variable sites.

On success, the script logs the number of retained variable sites and removed invariant sites.

Example:

```text
WARNING: Wrote output.ascbias.phy: 25 taxa, 12345 variable sites retained, 678 invariant sites removed
```

If no variable sites remain after filtering, the script exits with an error.

## IQ-TREE Example

```bash
python3 iqtree_ascbias.py -i input.phy -o input.ascbias.phy

iqtree2 -s input.ascbias.phy -m GTR+ASC
```

When performing model selection with `+ASC`, use the filtered alignment as the IQ-TREE input.

```bash
iqtree2 -s input.ascbias.phy -m MFP+ASC
```

## Notes

- This script is intended for DNA/RNA nucleotide alignments.
- Sites containing only `N`, `X`, `.`, `~`, `!`, `O`, `?`, and `-` are removed.
- In sequential PHYLIP input, `.` is treated as missing data.
- Unsupported alignment characters cause an error.
- PHYLIP files with spaces in taxon names are not supported.
- Confirmed that the output matches that of raxml_ascbias.py using the demo data from the repository
