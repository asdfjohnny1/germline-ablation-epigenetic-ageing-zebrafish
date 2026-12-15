# Sourced by scripts that submit jobs. slurm_submit sends a job script to sbatch with its logs in log/slurm/<LOG_RUN>/<job name>/.
# LOG_RUN names the analysis and defaults to main. The last argument is the job script and the others go to sbatch.
slurm_submit() {
  local script="${*: -1}" name dir out
  name=$(sed -n 's/^#SBATCH --job-name=//p' "$script" | head -n 1)
  dir="log/slurm/${LOG_RUN:-main}/${name:-$(basename "$script" .sh)}"
  mkdir -p "$dir"
  out="%x-%j"
  if [[ " $* " == *" --array"* ]] || grep -q '^#SBATCH --array' "$script"; then out="%x-%A-%a"; fi
  sbatch --parsable --export=ALL -o "${dir}/${out}.out" -e "${dir}/${out}.err" "$@"
}
