module purge 
module load nvidia
module load hdf5
module load miniforge3/24.11.0-0  
module load gsl/2.8
PYTHON="/home/j14001/.conda/envs/venv/bin/python"

OUT=results
mkdir -p ${OUT}
echo "p,ne,error" > ${OUT}/conv.csv

for p in 1 2 3; do
    mkdir -p data/p${p}
    for ne in 32 64 128; do   
        ne4=$(printf %04d ${ne})
        h5=${OUT}/h5/p${p}_ne${ne4}.h5
        frames=${OUT}/frames/p${p}_ne${ne4}
        movie=${OUT}/movie/p${p}_ne${ne4}.mp4

        mkdir -p $(dirname ${h5}) ${frames} $(dirname ${movie})

        ./run ${ne} ${p} ${h5} >> ${OUT}/conv.csv
        $PYTHON scripts/hdf5.py -f ${h5} -o ${frames}
        ffmpeg -r 30 -i ${frames}/frame_%05d.png -vf scale="trunc(iw/2)*2:trunc(ih/2)*2"  -vcodec libx264 -profile:v high -preset slower -pix_fmt yuv420p -g 30 -y ${movie}
    done
done