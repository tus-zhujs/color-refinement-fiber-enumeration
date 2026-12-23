# Benchmark inputs

- `instances.csv`: all 438 catalog entries in Groups A–L. Each row records
  the input identifier, construction parameters, graph6 representation
  (where redistributable), structural parameters, fiber identifier and known
  cardinality information. `alias_of` identifies the 12 entries omitted
  from the main 426-input comparison. Identifiers are not sequential.
- `representatives.csv`: the 48 representative and witness records from
  the structured-fiber tests. These are not extra inputs in the main
  comparison.

The columns `n,m,r,b,q,s` give graph order, size, cycle rank, number of
branch vertices, number of core paths and number of path types, respectively.
`fiber_id` identifies the fiber, while `instance_id` identifies a particular
input graph. `cardinality_source` records the source of catalog cardinality
information; an empty value is not a cardinality of zero.

Run `python scripts/materialize_inputs.py` from the repository root to write
the 406 internally constructed comparison inputs into `data/graphs/`
(with an index mapping IDs to filenames). Use `--include-aliases` to include
the 12 repeated-fiber inputs as well.

## Group L: external datasets

The 20 Group L entries are specified by the original TUDataset name and
1-based graph index in the `parameters` JSON field, rather than by
redistributed graph6 files. Obtain the original archives
[NCI1.zip](https://www.chrsmrrs.com/graphkerneldatasets/NCI1.zip) and
[PROTEINS.zip](https://www.chrsmrrs.com/graphkerneldatasets/PROTEINS.zip)
from [TUDataset](https://chrsmrrs.github.io/datasets/docs/datasets/).

Place the ZIP files, unmodified, in `data/archives/`, then run:

```sh
python scripts/materialize_inputs.py --archives data/archives
```

This checks the recorded SHA-256 archive digests, reads the original
adjacency and graph indicator files, uses the original graph indices and
ignores labels and attributes. With both matching archives, all 426
comparison inputs are available.

Please cite Morris et al. (2020) and the original dataset papers as requested
by TUDataset: Wale and Karypis (2006) for NCI1; Borgwardt et al. (2005) and
Dobson and Doig (2003) for PROTEINS. See the
[dataset citation instructions](https://chrsmrrs.github.io/datasets/docs/home/).
