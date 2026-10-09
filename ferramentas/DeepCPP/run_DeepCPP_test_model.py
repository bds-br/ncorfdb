from pathlib import Path
import sys

sys.path.append(str(Path(__file__).resolve().parent / "DeepCPP" / "code"))

import utils_lncRNA
from utils_lncRNA import test_model

test_model('../input_files/','../output_files/','experiment_chothani_v1_filtrado.fasta','human','sorf')
