#!/bin/bash

nohup bash -c '
python 1.run_experiment.py -i experiment_metadata_v1.json &&
python 1.run_experiment.py -i experiment_chothani_v1.json &&
python 1.run_experiment.py -i experiment_combined_tools_v1.json
' > output.log 2>&1 &

