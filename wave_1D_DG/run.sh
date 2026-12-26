#PBS -q regular-g
#PBS -l select=1
#PBS -l walltime=00:45:00
#PBS -W group_list=gj14
#PBS -j oe

module purge 
module load nvidia
module load hdf5
module load miniforge3/24.11.0-0  
cd ${PBS_O_WORKDIR}
PYTHON="/home/j14001/.conda/envs/venv/bin/python"
mkdir -p data frames movie
for p in 1 2 3 4; do
    mkdir -p data/p${p}
    for ne in 32 64 128 256; do   
        ./run $ne $p >> conv.dat
        ne4=$(printf %04d ${ne})
        mv wave.h5 data/p${p}/ne${ne4}.h5
        mkdir -p frames/p${p}_ne${ne4}
        $PYTHON hdf5.py -f data/p${p}/ne${ne4}.h5 -o frames/p${p}_ne${ne4}
        ffmpeg -r 30 -i frames/p${p}_ne${ne4}/frame_%05d.png -vf scale="trunc(iw/2)*2:trunc(ih/2)*2"  -vcodec libx264 -profile:v high -preset slower -pix_fmt yuv420p -g 30 -y movie/p${p}_ne${ne4}.mp4
    done
done