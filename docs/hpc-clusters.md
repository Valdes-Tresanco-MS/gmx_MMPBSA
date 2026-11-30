# Running gmx_MMPBSA on HPC clusters

`gmx_MMPBSA` runs on any HPC cluster that provides GROMACS and an MPI/OpenMP runtime. Submission syntax (Slurm, PBS, HTCondor, SGE, ...) varies between sites and changes over time, so **this page does not duplicate cluster-specific instructions**. Instead, it points to official HPC documentation that describes how to run `gmx_MMPBSA` on each cluster.

## Curated list

### Compute Canada / Digital Research Alliance of Canada
- **URL:** https://docs.alliancecan.ca/wiki/GROMACS#gmx_MMPBSA
- **Scheduler:** Slurm
- **Notes:** Dedicated section on `gmx_MMPBSA`, including module loading and MPI execution.

### NMRbox (USA)
- **URL:** https://nmrbox.org/
- **Scheduler:** HTCondor
- **Notes:** Shared filesystem; submissions should use `+Production = True` and `request_memory` >= 4 GB. `gmx_MMPBSA` runs in the vanilla universe.

## Contributing

If your HPC site maintains a public section on `gmx_MMPBSA`, please open an issue or submit a PR adding the site name, URL, scheduler, and a one-line note. Contributions are welcome.

## References

- Compute Canada GROMACS page: https://docs.alliancecan.ca/wiki/GROMACS
- NMRbox HTCondor tutorial: https://github.com/NMRbox/htcondor-tutorial
- `gmx_MMPBSA` documentation: https://valdes-tresanco-ms.github.io/gmx_MMPBSA/
