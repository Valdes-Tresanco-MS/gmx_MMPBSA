---
template: main.html
title:
---

## Before running gmx_MMPBSA

gmx_MMPBSA requires minimal preprocessing of the input structure and trajectory files. Before running gmx_MMPBSA,
complete the following checks.

??? tip "Check the structure supplied with `-cs`, `-rs`, or `-ls`"
        
    Visualize the structure contained in the structure input file given in the `-cs`, `-rs`, or `-ls` 
    options and make sure it is intact and centered (Figure 1, right). A "broken" structure (Figure 1, left) can
    produce inconsistent results.
    
    _Generate the structure from a *.tpr file:_
        
        gmx editconf -f md.tpr -o md.pdb
    
    <figure markdown="1">
    [![overview][4]][4]
      <figcaption markdown="1" style="margin-top:0;">
    **Figure 1.** Visualization of two input structure files. Left: "broken" structure; right: centered structure
      </figcaption>
    </figure>

[4]: assets/images/q_a/inconsistent_str.png

??? tip "Remove PBC artifacts from trajectories supplied with `-ct`, `-rt`, or `-lt`"

    Visualize the trajectory supplied with `-ct`, `-rt`, or `-lt` and make sure periodic-boundary artifacts have
    been removed (Figure 2, right). An unfitted or broken trajectory (Figure 2, left) can produce inconsistent results.
    
    Steps:

    1. Generate a group that contains both molecules
        
            gmx make_ndx -n index.ndx
    
            >1 | 12
    
            >q

        _Assuming 1 is the receptor and 12 is the ligand. This creates a new group (number 20 in this example)_
    
    2. Remove PBC artifacts
        
            gmx trjconv -s md.tpr -f md.xtc -o md_noPBC.xtc -pbc mol -center -n -ur compact
            center: 20 (created group)
            output: 0
    
    3. Remove rotation and translation relative to the reference structure (optional)
        
            gmx trjconv -s md.tpr -f md_noPBC.xtc -o md_fit.xtc -n -fit rot+trans
            fit: 20 (created group)
            output: 0
        
    4. Inspect the processed trajectory
        
        Make sure that the trajectory is intact and centered (Figure 2, right).

    5. If the process is unsuccessful, consider another option such as `-pbc nojump` (as suggested [here][5]).

    <figure markdown="1">
    [![overview][3]][3]
      <figcaption markdown="1" style="margin-top:0;">
    **Figure 2.** Visualization of two input trajectories. Left: trajectory with PBC artifacts;
    right: centered and fitted trajectory with PBC artifacts removed.
      </figcaption>
    </figure>

[3]: assets/images/q_a/traj_comp.gif
[5]: https://github.com/Valdes-Tresanco-MS/gmx_MMPBSA/issues/353

## Running gmx_MMPBSA

### Run locally

Activate your `gmx_MMPBSA` environment and run the command from your working directory. See the
[installation guide](installation.md) and [example input files](examples/README.md).

#### Serial

```bash
gmx_MMPBSA -O -i mmpbsa.in -cs com.tpr -ci index.ndx -cg 1 13 \
    -ct com_traj.xtc -cp topol.top
```

#### Parallel (MPI)

Use `mpirun` from the MPI implementation used by `mpi4py`. The example starts two MPI ranks.

```bash
mpirun -np 2 gmx_MMPBSA -O -i mmpbsa.in -cs com.tpr -ci index.ndx -cg 1 13 \
    -ct com_traj.xtc -cp topol.top
```

!!! warning "GROMACS executable for MPI runs"
    Use `gmx` when launching `gmx_MMPBSA` with MPI. An MPI-enabled GROMACS executable such as `gmx_mpi` or `gmx_mpi_d`
    can conflict with the MPI library used by `mpi4py`. [Example of an MPI conflict](https://github.com/Valdes-Tresanco-MS/gmx_MMPBSA/issues/26)

### Run on an HPC system { #hpc-systems }

This is a list of HPC systems and online services that provide `gmx_MMPBSA` as a prebuilt module or Conda environment. We tried to include links to the system's documentation for running `gmx_MMPBSA`. If you know of another HPC system that provides `gmx_MMPBSA`, please open an issue or pull request with the platform name and a link to its `gmx_MMPBSA` application, documentation, or software listing.
Follow the HPC provider's documentation for current software versions, access requirements, and job submission instructions.

<table markdown="block">
<thead>
  <tr>
    <th scope="col">HPC system</th>
    <th scope="col">Availability</th>
    <th scope="col">Documentation</th>
  </tr>
</thead>
<tbody markdown="block">
<tr>
  <td>Aristotle University of Thessaloniki (Aristotle HPC)</td>
  <td>Provides a prebuilt Conda environment and a Slurm example that runs <code>gmx_MMPBSA_test</code>.</td>
  <td><a href="https://hpc.it.auth.gr/applications/gmxmmpbsa/">gmx_MMPBSA application guide</a></td>
</tr>
<tr>
  <td>Cornell BioHPC Cloud</td>
  <td>Provides a Conda environment and documents how to activate it.</td>
  <td><a href="https://biohpc.cornell.edu/lab/userguide.aspx?a=software&amp;i=1180#c">gmx_MMPBSA software entry</a></td>
</tr>
<tr>
  <td>Digital Research Alliance of Canada</td>
  <td>Provides cluster-specific instructions for installing and running <code>gmx_MMPBSA</code>.</td>
  <td><a href="https://docs.alliancecan.ca/wiki/GROMACS#gmx_MMPBSA">gmx_MMPBSA section of the GROMACS guide</a></td>
</tr>
<tr>
  <td>Istanbul Technical University (UHeM)</td>
  <td>Training material shows how to create a Conda environment and run <code>gmx_MMPBSA</code> with Slurm.</td>
  <td><a href="https://acikders.ulakbim.gov.tr/pluginfile.php/24225/mod_resource/content/1/Lesson-3.pdf">gmx_MMPBSA training lesson (PDF)</a></td>
</tr>
<tr>
  <td>Medical College of Wisconsin Research Computing</td>
  <td>Lists <code>gmx_mmpbsa</code> among the installed chemistry packages.</td>
  <td><a href="https://docs.rcc.mcw.edu/software/cluster-pkg-list/#chemistry">Cluster package list</a></td>
</tr>
<tr id="nmrbox-htcondor-example" markdown="block">
<td>NMRbox</td>
<td>Supports job submission through HTCondor.</td>
<td markdown="block">

[NMRbox HTCondor tutorial](https://github.com/NMRbox/htcondor-tutorial)

??? example "gmx_MMPBSA submit file and commands"

    This example runs one `gmx_MMPBSA` calculation on an NMRbox production node. It is adapted from the original
    [contribution in PR #658](https://github.com/Valdes-Tresanco-MS/gmx_MMPBSA/blob/b87e1f9d4987ab4c6dd7826f7d2a407dccf1ae23/docs/examples/HTCondor_NMRbox.md).

    On NMRbox, activate the environment that provides `gmx_MMPBSA`, AmberTools, and GROMACS. Use
    `command -v gmx_MMPBSA` to find the absolute executable path and substitute it below. Save the submit file as
    `gmx_mmpbsa.sub` in the same directory as your input files, under your shared NMRbox home directory. The job uses
    that directory for both inputs and outputs.
    
    > **NMRbox-specific notes:**
    > - **Executable and environment setup:** `/usr/local/gromacs/bin/gmx_MMPBSA` is the correct path on production NMRbox nodes. The `+Production = True` attribute guarantees the job runs only on nodes with the full NMRbox software stack (including GROMACS and MPI), so `gmx_MMPBSA` and its dependencies are guaranteed to be present in `PATH`.
    > - **`+Production` setting:** On NMRbox, production machines carry the full NMR software registry, while compute-only machines do not. Since `gmx_MMPBSA` depends on `gmx` and MPI binaries at runtime, `+Production = True` is the correct default for this example.
    > - **Shared-filesystem instructions:** All NMRbox compute nodes share the same filesystem (`FileSystemDomain = "nmrbox.org"`), so `should_transfer_files = NO` and `transfer_executable = FALSE` are safe and recommended. The only caveat is that the working directory must be under the user home (or a subdirectory), not in `scratch/` or another machine-specific temporary directory.
    > - **GPU targeting (optional):** To target a specific GPU capability (L40S = 8.9, H100 = 9.0), add `requirements = (GPUs_Capability >= 8)` to the submit file.

    ```ini
    universe = vanilla
    executable = /absolute/path/to/gmx_MMPBSA
    arguments = -O -nogui -i mmpbsa.in -cs complex.tpr -ci index.ndx -cg 1 13 \
                -ct complex.xtc -cp topol.top -o FINAL_RESULTS.dat -eo FINAL_RESULTS.csv
    getenv = True

    log = logs/mmpbsa.log
    output = logs/mmpbsa.out
    error = logs/mmpbsa.err

    request_cpus = 1
    request_memory = 4GB
    request_disk = 5GB

    +Production = True
    should_transfer_files = NO
    transfer_executable = FALSE

    queue 1
    ```

    Adjust the input paths and group numbers for your system. The `+Production` setting selects NMRbox production nodes,
    and the transfer settings use the shared filesystem. The memory and disk requests are example values. Monitor the
    first job and adjust them for your workload, especially for per-residue decomposition.

    From the job directory, create the log directory, submit the job, and check the queue.

    ```bash
    mkdir -p logs
    condor_submit gmx_mmpbsa.sub
    condor_q -nobatch
    ```

    Once the job starts, use `tail -f logs/mmpbsa.out` to follow its output. For multiple calculations, submit each
    from its own working directory so intermediate files and results stay with the corresponding job.

    The original contribution also included an example for generating a trajectory with GPU-enabled GROMACS on NMRbox.
    [GROMACS GPU submit example from PR #658](https://github.com/Valdes-Tresanco-MS/gmx_MMPBSA/blob/b87e1f9d4987ab4c6dd7826f7d2a407dccf1ae23/docs/htcondor_example.md)

</td>
</tr>
<tr>
  <td>Shanghai Jiao Tong University HPC</td>
  <td>Lists installed versions and provides Slurm examples for Siyuan-1 and π2.0, including the KOS environment.</td>
  <td><a href="https://docs.hpc.sjtu.edu.cn/app/engineeringscience/gmx_mmpbsa.html">gmx_MMPBSA application guide</a></td>
</tr>
<tr>
  <td>University of Nebraska Holland Computing Center (Swan)</td>
  <td>Lists the <code>gmx_mmpbsa/1.6</code> module and its GCC and Open MPI dependencies.</td>
  <td><a href="https://hcc.unl.edu/docs/applications/modules/available_software_for_swan/">Swan software catalog</a></td>
</tr>
<tr>
  <td>Wesleyan University</td>
  <td>Cluster software notes record a lab installation of <code>gmx_MMPBSA</code> and related dependency issues.</td>
  <td><a href="https://dokuwiki.wesleyan.edu/doku.php?id=cluster:215">Cluster software notes</a></td>
</tr>
</tbody>
</table>

### Use an online service { #online-services }

| Service | Workflow | Provider page |
| --- | --- | --- |
| Neurosnap | Runs MM/PBSA or MM/GBSA using the results of a Neurosnap GROMACS job. | [gmx_MMPBSA guide](https://neurosnap.ai/how-to-use/gmx_MMPBSA) |
| ProteinIQ | Provides a web form for configuring and submitting MM/PBSA and MM/GBSA jobs with GROMACS inputs. | [gmx_MMPBSA web app](https://proteiniq.io/app/gmx-mmpbsa) |
| SilicoXplore | Uses `gmx_MMPBSA` in its browser-based SilicoGBSA module for MM/GBSA and MM/PBSA analysis of trajectories. | [SilicoXplore module catalog](https://silicoxplore.ai/modules/silicogbsa/) |

### MPI performance and memory

`gmx_MMPBSA` uses MPI to parallelize energy calculations across trajectory frames. Topology preparation, mutation
setup, and trajectory splitting run on a single rank. The preprocessing time depends on the system and stays the same
for serial and MPI runs. Standard AmberTools and GROMACS builds support this workflow.

- **Scaling.** Each rank loads the topologies it needs, so the overhead can outweigh the speedup as the number of
  ranks approaches the number of frames.
- **RISM.** A serial run can reuse the previous frame's solution as a starting point. Distributing frames across ranks
  reduces that benefit, so adding ranks can slow the calculation.
- **Normal-mode analysis (nmode).** Estimate the memory needed on each node by multiplying the memory needed for one
  frame by the number of ranks on that node.

<figure markdown="1">
![MPI scaling benchmark for MM/PBSA and MM/GBSA](assets/images/mmpbsa_py_mpi.png){ width=70% style="display: block; margin: 0 auto"}
  <figcaption markdown="1" style="margin-top:0;">
  **Figure 3.** MPI scaling of MM/PBSA and MM/GBSA calculations on 200 frames of a 5,910-atom complex. MM/GBSA was
  about five times faster in this benchmark. The calculations ran on NICS Keeneland with two six-core Intel Westmere
  CPUs per node and a QDR InfiniBand interconnect. [MMPBSA.py paper](https://pubs.acs.org/doi/10.1021/ct300418h)
  </figcaption>
</figure>
