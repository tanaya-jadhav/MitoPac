mkdir output

srun -J snakemake \
	--export=ALL \
	-p defq \
	-t 120:00:00 \
	-n 1 \
	--mem-per-cpu=70G \
	-D $PWD \
	-o logs/Mito_snakemake.out \
	-e logs/Mito_snakemake.err \
	$PWD/snakemake.script.sh &
