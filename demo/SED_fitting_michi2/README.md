# michi2 SED fitting demos

Each demo directory contains only what is needed: the photometry, a README and
`run_demo.bash`. The script deploys the model libraries and the filter curves
from `data/` of the toolkit into a working directory (`run_<name>/`), runs a
30-trial smoke test and then the fit. The demo directory itself stays as it is;
the unzipped libraries and the outputs are in the working directory and are not
committed.

| Example | Directory | What it shows | Runtime |
|---------|-----------|---------------|---------|
| **1. Minimal** (start here) | [`GN20/`](GN20/) | 10-band optical–FIR SED of GN20 (z=4.055); BC03.MultiAge + DL07UPD2010 | a few minutes at `-sampling 3000` |
| **2. A nearby luminous infrared galaxy** | [`Arp220/`](Arp220/) | 88 bands from the UV to the submillimetre of Arp220 (z = 0.018), compiled from the literature; FSPS stellar library | about 1 minute at `-sampling 1000` |
| **3. A³COSMOS source** | [`ID_628146/`](ID_628146/) | ~100-band UV–radio photometry of an A³COSMOS source (z=1.4456) | ~5 min at `-sampling 3000` |

All are run the same way (BASH shell):

```bash
source /path/to/Crab.Toolkit.michi2/SETUP.bash
cd GN20/          # or Arp220/, ID_628146/
bash run_demo.bash
```

`SAMPLING`, `PARALLEL` and `WORKDIR` can be set as environment variables; see
the README of each demo.
