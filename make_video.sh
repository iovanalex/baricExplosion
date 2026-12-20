#!/usr/bin/env bash
# Full pipeline: model -> river -> video. Run from the repository root. Needs Python 3 + ffmpeg.
set -euo pipefail
mkdir -p output && cd output
SNAP=1 TAG=central python3 ../src/model.py          # air dispersion (central scenario: 200 MW, tau 30 h)
python3 ../src/river.py                             # Sava -> Danube transport
python3 ../src/intro.py
ffmpeg -loglevel error -y -framerate 30 -i intro_en.png \
  -vf "format=yuv420p,loop=-1:1,trim=duration=4.5,fade=t=in:st=0:d=0.5,fade=t=out:st=4.0:d=0.5" \
  -c:v libx264 -preset veryfast -crf 20 -pix_fmt yuv420p -r 30 intro_en.mp4
python3 ../src/render.py video main_en.mp4
printf "file 'intro_en.mp4'\nfile 'main_en.mp4'\n" > concat.txt
ffmpeg -loglevel error -y -f concat -safe 0 -i concat.txt -c copy Baric_dispersion_simulation_96h_EN.mp4
echo "Video: output/Baric_dispersion_simulation_96h_EN.mp4"
