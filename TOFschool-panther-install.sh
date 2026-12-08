#!/bin/bash

mkdir -p TOFSchool
cd TOFSchool
git clone --recurse-submodules -b TOFSchool --depth 1 https://github.com/PaNOSC-ViNYL/instrument_database.git
cd instrument_database

export DO_NOT_TRACK=1
wget -qO- https://pixi.sh/install.sh | sh
export PATH="$HOME/.pixi/bin:$PATH" >> ~/.bashrc

source ~/.bashrc
pixi run deps
pixi run install_kernel
sed -i "/pixi/d;/argv/ a \"$HOME/.pixi/bin/pixi\", \"run\", \"python\"," $HOME/.local/share/jupyter/kernels/dt/kernel.json
