#!/bin/bash
# example SLURM submission script to run multiple instances of the single spiking neuron simulation
#
#
#SBATCH --job-name=NAME_OF_YOUR_JOB
#SBATCH --output=NAME_OF_YOUR_JOB_-%j.log   
#
#SBATCH --reservation=ANONYMIZED
#SBATCH --nodelist=ANONYMIZED
#
#Define the number of hours the job should run. 
#Maximum runtime is limited to 10 days, ie. 240 hours
#SBATCH --time=36:00:00
#
#Define the amount of RAM used by your job in GigaBytes
#SBATCH --mem=10G
#
#SBATCH --no-requeue
#
#Do not export the local environment to the compute nodes
#SBATCH --export=NONE
unset SLURM_EXPORT_ENV
#
#for single-CPU jobs make sure that they use a single thread
export OMP_NUM_THREADS=1
#
#load the respective software module you intend to use
module purge
module load cmake/3.26.3
module load openmpi/4.1.4
module load boost/1.80.0
#
#run the respective binary through SLURM's srun
srun --cpu_bind=verbose path_to_sim/sim_Hysteresis_SingleNeuron --ID Tim3Hz_1 --ruleIE a0.02a0.02a-0.12a0a1a1a
srun --cpu_bind=verbose path_to_sim/sim_Hysteresis_SingleNeuron --ID Tim3Hz_2 --ruleIE a0.02a0.02a-0.12a0a1a1a
srun --cpu_bind=verbose path_to_sim/sim_Hysteresis_SingleNeuron --ID Tim3Hz_3 --ruleIE a0.02a0.02a-0.12a0a1a1a
srun --cpu_bind=verbose path_to_sim/sim_Hysteresis_SingleNeuron --ID Tim3Hz_4 --ruleIE a0.02a0.02a-0.12a0a1a1a
srun --cpu_bind=verbose path_to_sim/sim_Hysteresis_SingleNeuron --ID Tim3Hz_5 --ruleIE a0.02a0.02a-0.12a0a1a1a
srun --cpu_bind=verbose path_to_sim/sim_Hysteresis_SingleNeuron --ID Tim3Hz_6 --ruleIE a0.02a0.02a-0.12a0a1a1a
srun --cpu_bind=verbose path_to_sim/sim_Hysteresis_SingleNeuron --ID Tim3Hz_7 --ruleIE a0.02a0.02a-0.12a0a1a1a
srun --cpu_bind=verbose path_to_sim/sim_Hysteresis_SingleNeuron --ID Tim3Hz_8 --ruleIE a0.02a0.02a-0.12a0a1a1a
srun --cpu_bind=verbose path_to_sim/sim_Hysteresis_SingleNeuron --ID Tim3Hz_9 --ruleIE a0.02a0.02a-0.12a0a1a1a
srun --cpu_bind=verbose path_to_sim/sim_Hysteresis_SingleNeuron --ID Tim3Hz_10 --ruleIE a0.02a0.02a-0.12a0a1a1a