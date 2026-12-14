# Configuration

| file | content |
|---|---|
| [`paths.env`](paths.env) | every path the scripts use (data root, results, scratch, databases, conda); source it with bash before running a script. Local overrides go in `paths.local.env` (ignored by git). |
| [`link_results_from_share.sh`](link_results_from_share.sh) | builds a symlink tree with the original `results/` folder names from the renumbered copy on group storage (see `../README.md`). |
| [`envs/`](envs/) | the analysis environments besides `cancer`: `atlas.explicit.txt` and `verify.explicit.txt` (conda explicit lists; `conda create -p <prefix> --file <list>`) and `stats.requirements.txt` (pip). |
