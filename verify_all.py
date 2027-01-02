#!/usr/bin/env python3
"""Standalone zero-dependency verification suite for the Determinantal S^2 Sigma Model.

Runs identically under `python3 -B verify_all.py` and `python3 -B -O verify_all.py`
because it uses zero `assert` statements (enforced by AST self-audit).
Use `--self-test-tamper` to run isolated tamper-detection probes in a temp copy.
"""

import ast
import cmath
import hashlib
import json
import math
import pathlib
import re
import shutil
import sys
import tempfile
import unicodedata


CONCEPT_DOIS = (
    "10.5281/zenodo.24793340",
    "10.5281/zenodo.24791651",
    "10.5281/zenodo.24792304",
    "10.5281/zenodo.24792423",
    "10.5281/zenodo.24792542",
    "10.5281/zenodo.24792696",
    "10.5281/zenodo.24790699",
    "10.5281/zenodo.24792812",
    "10.5281/zenodo.24793087",
)

EXPECTED_DOCS = (
    "00_HOW_TO_DISCUSS_WITH_AI.md",
    "BLIND_00_DETERMINANTAL_S2_MODEL.md",
    "BLIND_01_PROTON.md",
    "BLIND_02_NEUTRINO.md",
    "BLIND_03_NUCLEAR_BINDING.md",
    "BLIND_04_LIGHT_AND_CHARGE.md",
    "BLIND_05_SPIN_AND_QUANTUM_PHASE.md",
    "BLIND_06_GRAVITY_AND_OPTICAL_GEOMETRY.md",
    "BLIND_07_LATE_COSMOLOGY.md",
    "BLIND_08_ELECTRON.md",
    "BLIND_09_UNIQUE_L_ALPHA_STRUCTURAL_LAWS.md",
)

PROTOCOL_FILES = (
    "docs/protocols/README.md",
    "docs/protocols/LAB_01_NBN_THZ_HIGGS.md",
    "docs/protocols/LAB_02_NBTIN_BI_JTWPA.md",
    "docs/protocols/LAB_03_QET_PURCELL_STASIS.md",
    "docs/protocols/LAB_04_FEGE_3D_HOPFIONS.md",
    "docs/protocols/LAB_05_COMOVING_AFM_AND_CUMULANT_JUMP.md",
)

DATA_FILES = (
    "sheet_crossover_and_impedance.json",
    "stored_momentum_and_one_eighteenth.json",
    "milne_memory_and_crossing_shift.json",
    "trapped_cones_and_sech_layers.json",
    "unified_branch_pregeometry_and_solitons_v3.json",
    "blind_09_unique_laws.json",
)
FIGURES = tuple(
    f"docs/{name[:-3]}_FIG1.png"
    for name in EXPECTED_DOCS
    if name.startswith("BLIND_") and not name.startswith("BLIND_09_")
)
HERO = "assets/hero_preview_determinantal_s2.png"
PREDICTION_DIR = "predictions/2026-12-06-proton-electron-mass-ratio-drift"
MERCURY_PRED_DIR = "predictions/2026-12-07-mercury-bepicolombo-1pn"
PREDICTION_FILES = (
    "predictions/README.md",
    f"{PREDICTION_DIR}/FROZEN_PREDICTION_PROTON_ELECTRON_DRIFT_2026_12_06.md",
    f"{PREDICTION_DIR}/prediction_certificate.json",
    f"{PREDICTION_DIR}/verify_frozen_prediction.py",
    f"{PREDICTION_DIR}/SHA256SUMS_PREDICTION.txt",
    f"{MERCURY_PRED_DIR}/FROZEN_PREDICTION_MERCURY_1PN_BEPICOLOMBO_2026_12_07.md",
    f"{MERCURY_PRED_DIR}/MERCURY_1PN_BEPICOLOMBO_CASSINI_Q2_FIG1.png",
    f"{MERCURY_PRED_DIR}/mercury_prediction_certificate.json",
    f"{MERCURY_PRED_DIR}/verify_mercury_1pn.py",
    f"{MERCURY_PRED_DIR}/SHA256SUMS_MERCURY.txt",
)
DATA_ZIP_FILES = tuple(
    sorted(
        (
            "CREDITS.md",
            "LICENSE",
            "verify_all.py",
            *PREDICTION_FILES,
            *(f"data/{name}" for name in DATA_FILES),
        )
    )
)
STANDARD_DIR = "standards/s2-pattern-language-edition-1"
STANDARD_FILES = (
    f"{STANDARD_DIR}/README_S2_PATTERN_LANGUAGE.md",
    f"{STANDARD_DIR}/S2_PATTERN_AND_COLOUR_FIBRE_LANGUAGE_EDITION_1.md",
    f"{STANDARD_DIR}/SHA256SUMS_S2_PATTERN_LANGUAGE.txt",
    f"{STANDARD_DIR}/ZENODO_CARD_S2_PATTERN_LANGUAGE.md",
    f"{STANDARD_DIR}/s2_pattern_language_data.json",
    f"{STANDARD_DIR}/verify_s2_pattern_language.py",
)
GUIDE_DOCS = (
    "docs/README.md",
    "lab/README.md",
    "archive/v4/V4_INDEX.md",
    "guide/README.md",
    "guide/ai.md",
    "guide/equation.md",
    "guide/experiments.md",
    "guide/map.md",
    "guide/verify.md",
)
RELEASE_FILES = (
    'v5/encounters/studies/s919.json',
    'v5/encounters/studies/s919.py',
    'v5/encounters/studies/s920.json',
    'v5/encounters/studies/s920.py',
    'v5/encounters/studies/s921.json',
    'v5/encounters/studies/s921.py',
    'v5/encounters/studies/s922.json',
    'v5/encounters/studies/s922.py',
    'v5/encounters/studies/s923.json',
    'v5/encounters/studies/s923.py',
    'v5/encounters/studies/s924.json',
    'v5/encounters/studies/s924.py',
    'v5/encounters/studies/s925.json',
    'v5/encounters/studies/s925.py',
    'v5/encounters/studies/s926.json',
    'v5/encounters/studies/s926.py',
    'v5/encounters/studies/s927.json',
    'v5/encounters/studies/s927.py',
    'v5/encounters/studies/s928.json',
    'v5/encounters/studies/s928.py',
    'v5/encounters/studies/s929.json',
    'v5/encounters/studies/s929.py',
    'v5/encounters/studies/s930.json',
    'v5/encounters/studies/s930.py',
    'v5/encounters/studies/s931.json',
    'v5/encounters/studies/s931.py',
    'v5/encounters/studies/s932.json',
    'v5/encounters/studies/s932.py',
    'v5/encounters/studies/s933.json',
    'v5/encounters/studies/s933.py',
    'v5/encounters/studies/s934.json',
    'v5/encounters/studies/s934.py',
    'v5/encounters/studies/s935.json',
    'v5/encounters/studies/s935.py',
    'v5/encounters/studies/s936.json',
    'v5/encounters/studies/s936.py',
    'v5/encounters/studies/s937.json',
    'v5/encounters/studies/s937.py',
    'v5/encounters/studies/s938.json',
    'v5/encounters/studies/s938.py',
    'v5/encounters/studies/s939.json',
    'v5/encounters/studies/s939.py',
    'v5/encounters/studies/s940.json',
    'v5/encounters/studies/s940.py',
    'v5/encounters/studies/s941.json',
    'v5/encounters/studies/s941.py',
    'v5/encounters/studies/s942.json',
    'v5/encounters/studies/s942.py',
    'v5/encounters/studies/s943.json',
    'v5/encounters/studies/s943.py',
    'v5/encounters/studies/s944.json',
    'v5/encounters/studies/s944.py',
    'v5/encounters/studies/s945.json',
    'v5/encounters/studies/s945.py',
    'v5/encounters/studies/s946.json',
    'v5/encounters/studies/s946.py',
    'v5/response/README.md',
    'v5/response/axial.json',
    'v5/BLIND/memory.md',
    'v5/BLIND_START/memory.md',
    'v5/memory/README.md',
    'v5/memory/axial.json',
    'v5/BLIND/order.md',
    'v5/BLIND_START/order.md',
    'v5/encounters/studies/s1000.json',
    'v5/encounters/studies/s1000.py',
    'v5/encounters/studies/s1001.json',
    'v5/encounters/studies/s1001.py',
    'v5/encounters/studies/s1002.json',
    'v5/encounters/studies/s1002.py',
    'v5/encounters/studies/s1003.json',
    'v5/encounters/studies/s1003.py',
    'v5/encounters/studies/s1004.json',
    'v5/encounters/studies/s1004.py',
    'v5/encounters/studies/s1005.json',
    'v5/encounters/studies/s1005.py',
    'v5/encounters/studies/s1006.json',
    'v5/encounters/studies/s1006.py',
    'v5/encounters/studies/s1007.json',
    'v5/encounters/studies/s1007.py',
    'v5/encounters/studies/s1008.json',
    'v5/encounters/studies/s1008.py',
    'v5/encounters/studies/s1009.json',
    'v5/encounters/studies/s1009.py',
    'v5/encounters/studies/s1010.json',
    'v5/encounters/studies/s1010.py',
    'v5/encounters/studies/s1011.json',
    'v5/encounters/studies/s1011.py',
    'v5/encounters/studies/s1012.json',
    'v5/encounters/studies/s1012.py',
    'v5/encounters/studies/s1013.json',
    'v5/encounters/studies/s1013.py',
    'v5/encounters/studies/s1014.json',
    'v5/encounters/studies/s1014.py',
    'v5/encounters/studies/s1015.json',
    'v5/encounters/studies/s1015.py',
    'v5/encounters/studies/s1016.json',
    'v5/encounters/studies/s1016.py',
    'v5/encounters/studies/s1017.json',
    'v5/encounters/studies/s1017.py',
    'v5/encounters/studies/s1018.json',
    'v5/encounters/studies/s1018.py',
    'v5/encounters/studies/s1019.json',
    'v5/encounters/studies/s1019.py',
    'v5/encounters/studies/s1020.json',
    'v5/encounters/studies/s1020.py',
    'v5/encounters/studies/s1021.json',
    'v5/encounters/studies/s1021.py',
    'v5/encounters/studies/s1022.json',
    'v5/encounters/studies/s1022.py',
    'v5/encounters/studies/s1023.json',
    'v5/encounters/studies/s1023.py',
    'v5/encounters/studies/s1024.json',
    'v5/encounters/studies/s1024.py',
    'v5/encounters/studies/s1025.json',
    'v5/encounters/studies/s1025.py',
    'v5/encounters/studies/s1026.json',
    'v5/encounters/studies/s1026.py',
    'v5/encounters/studies/s1027.json',
    'v5/encounters/studies/s1027.py',
    'v5/encounters/studies/s1028.json',
    'v5/encounters/studies/s1028.py',
    'v5/encounters/studies/s1029.json',
    'v5/encounters/studies/s1029.py',
    'v5/encounters/studies/s1030.json',
    'v5/encounters/studies/s1030.py',
    'v5/encounters/studies/s1031.json',
    'v5/encounters/studies/s1031.py',
    'v5/encounters/studies/s1032.json',
    'v5/encounters/studies/s1032.py',
    'v5/encounters/studies/s1033.json',
    'v5/encounters/studies/s1033.py',
    'v5/encounters/studies/s1034.json',
    'v5/encounters/studies/s1034.py',
    'v5/encounters/studies/s976.json',
    'v5/encounters/studies/s976.py',
    'v5/encounters/studies/s977.json',
    'v5/encounters/studies/s977.py',
    'v5/encounters/studies/s978.json',
    'v5/encounters/studies/s978.py',
    'v5/encounters/studies/s979.json',
    'v5/encounters/studies/s979.py',
    'v5/encounters/studies/s980.json',
    'v5/encounters/studies/s980.py',
    'v5/encounters/studies/s981.json',
    'v5/encounters/studies/s981.py',
    'v5/encounters/studies/s982.json',
    'v5/encounters/studies/s982.py',
    'v5/encounters/studies/s983.json',
    'v5/encounters/studies/s983.py',
    'v5/encounters/studies/s984.json',
    'v5/encounters/studies/s984.py',
    'v5/encounters/studies/s985.json',
    'v5/encounters/studies/s985.py',
    'v5/encounters/studies/s986.json',
    'v5/encounters/studies/s986.py',
    'v5/encounters/studies/s987.json',
    'v5/encounters/studies/s987.py',
    'v5/encounters/studies/s988.json',
    'v5/encounters/studies/s988.py',
    'v5/encounters/studies/s989.json',
    'v5/encounters/studies/s989.py',
    'v5/encounters/studies/s990.json',
    'v5/encounters/studies/s990.py',
    'v5/encounters/studies/s991.json',
    'v5/encounters/studies/s991.py',
    'v5/encounters/studies/s992.json',
    'v5/encounters/studies/s992.py',
    'v5/encounters/studies/s993.json',
    'v5/encounters/studies/s993.py',
    'v5/encounters/studies/s994.json',
    'v5/encounters/studies/s994.py',
    'v5/encounters/studies/s995.json',
    'v5/encounters/studies/s995.py',
    'v5/encounters/studies/s996.json',
    'v5/encounters/studies/s996.py',
    'v5/encounters/studies/s997.json',
    'v5/encounters/studies/s997.py',
    'v5/encounters/studies/s998.json',
    'v5/encounters/studies/s998.py',
    'v5/encounters/studies/s999.json',
    'v5/encounters/studies/s999.py',
    'v5/selection/README.md',
    'v5/BLIND/recross.md',
    'v5/BLIND_START/recross.md',
    'v5/encounters/studies/s1035.json',
    'v5/encounters/studies/s1035.py',
    'v5/encounters/studies/s1036.json',
    'v5/encounters/studies/s1036.py',
    'v5/encounters/studies/s1037.json',
    'v5/encounters/studies/s1037.py',
    'v5/encounters/studies/s1038.json',
    'v5/encounters/studies/s1038.py',
    'v5/encounters/studies/s1039.json',
    'v5/encounters/studies/s1039.py',
    'v5/encounters/studies/s1040.json',
    'v5/encounters/studies/s1040.py',
    'v5/encounters/studies/s1041.json',
    'v5/encounters/studies/s1041.py',
    'v5/encounters/studies/s1042.json',
    'v5/encounters/studies/s1042.py',
    'v5/encounters/studies/s1043.json',
    'v5/encounters/studies/s1043.py',
    'v5/encounters/studies/s1044.json',
    'v5/encounters/studies/s1044.py',
    'v5/encounters/studies/s1045.json',
    'v5/encounters/studies/s1045.py',
    'v5/encounters/studies/s1046.json',
    'v5/encounters/studies/s1046.py',
    'v5/encounters/studies/s1047.json',
    'v5/encounters/studies/s1047.py',
    'v5/encounters/studies/s1048.json',
    'v5/encounters/studies/s1048.py',
    'v5/encounters/studies/s1049.json',
    'v5/encounters/studies/s1049.py',
    'v5/encounters/studies/s1050.json',
    'v5/encounters/studies/s1050.py',
    'v5/encounters/studies/s1051.json',
    'v5/encounters/studies/s1051.py',
    'v5/encounters/studies/s1052.json',
    'v5/encounters/studies/s1052.py',
    'v5/encounters/studies/s1053.json',
    'v5/encounters/studies/s1053.py',
    'v5/encounters/studies/s1054.json',
    'v5/encounters/studies/s1054.py',
    'v5/encounters/studies/s1055.json',
    'v5/encounters/studies/s1055.py',
    'v5/return/EVIDENCE.md',
    'v5/return/README.md',
    'v5/return/RELAY.md',
    'v5/return/check.py',
    'v5/return/comparisons.json',
    'v5/return/forecast.py',
    'v5/return/index.html',
    'v5/return/matched.json',
    'v5/return/paths.json',
    'v5/return/predictions.json',
    'v5/return/relay.py',
    'v5/return/replay.py',
    'v5/return/sources.json',
    'v5/return/summary.json',
    'v5/return/weak.py',
    'v5/return/windows.json',
    'v5/BLIND/concentration.md',
    'v5/BLIND_START/concentration.md',
    'v5/encounters/studies/s1056.json',
    'v5/encounters/studies/s1056.py',
    'v5/encounters/studies/s1057.json',
    'v5/encounters/studies/s1057.py',
    'v5/encounters/studies/s1058.json',
    'v5/encounters/studies/s1058.py',
    'v5/encounters/studies/s1059.json',
    'v5/encounters/studies/s1059.py',
    'v5/encounters/studies/s1060.json',
    'v5/encounters/studies/s1060.py',
    'v5/encounters/studies/s1061.json',
    'v5/encounters/studies/s1061.py',
    'v5/encounters/studies/s1062.json',
    'v5/encounters/studies/s1062.py',
    'v5/encounters/studies/s1063.json',
    'v5/encounters/studies/s1063.py',
    'v5/encounters/studies/s1064.json',
    'v5/encounters/studies/s1064.py',
    'v5/encounters/studies/s1065.json',
    'v5/encounters/studies/s1065.py',
    'v5/encounters/studies/s1066.json',
    'v5/encounters/studies/s1066.py',
    'v5/encounters/studies/s1067.json',
    'v5/encounters/studies/s1067.py',
    'v5/encounters/studies/s1068.json',
    'v5/encounters/studies/s1068.py',
    'v5/encounters/studies/s1069.json',
    'v5/encounters/studies/s1069.py',
    'v5/encounters/studies/s1070.json',
    'v5/encounters/studies/s1070.py',
    'v5/encounters/studies/s1071.json',
    'v5/encounters/studies/s1071.py',
    'v5/encounters/studies/s1072.json',
    'v5/encounters/studies/s1072.py',
    'v5/encounters/studies/s1073.json',
    'v5/encounters/studies/s1073.py',
    'v5/encounters/studies/s1074.json',
    'v5/encounters/studies/s1074.py',
    'v5/encounters/studies/s1075.json',
    'v5/encounters/studies/s1075.py',
    'v5/encounters/studies/s1076.json',
    'v5/encounters/studies/s1076.py',
    'v5/encounters/studies/s1077.json',
    'v5/encounters/studies/s1077.py',
    'v5/encounters/studies/s1078.json',
    'v5/encounters/studies/s1078.py',
    'v5/encounters/studies/s1079.json',
    'v5/encounters/studies/s1079.py',
    'v5/encounters/studies/s1080.json',
    'v5/encounters/studies/s1080.py',
    'v5/encounters/studies/s1081.json',
    'v5/encounters/studies/s1081.py',
    'v5/encounters/studies/s1082.json',
    'v5/encounters/studies/s1082.py',
    'v5/encounters/studies/s1083.json',
    'v5/encounters/studies/s1083.py',
    'v5/encounters/studies/s1084.json',
    'v5/encounters/studies/s1084.py',
    'v5/encounters/studies/s1085.json',
    'v5/encounters/studies/s1085.py',
    'v5/encounters/studies/s1086.json',
    'v5/encounters/studies/s1086.py',
    'v5/encounters/studies/s1087.json',
    'v5/encounters/studies/s1087.py',
    'v5/encounters/studies/s1088.json',
    'v5/encounters/studies/s1088.py',
    'v5/encounters/studies/s1089.json',
    'v5/encounters/studies/s1089.py',
    'v5/encounters/studies/s1090.json',
    'v5/encounters/studies/s1090.py',
    'v5/encounters/studies/s1091.json',
    'v5/encounters/studies/s1091.py',
    'v5/encounters/studies/s1092.json',
    'v5/encounters/studies/s1092.py',
    'v5/encounters/studies/s1093.json',
    'v5/encounters/studies/s1093.py',
    'v5/encounters/studies/s1094.json',
    'v5/encounters/studies/s1094.py',
    'v5/encounters/studies/s1095.json',
    'v5/encounters/studies/s1095.py',
    'v5/encounters/studies/s1096.json',
    'v5/encounters/studies/s1096.py',
    'v5/encounters/studies/s1097.json',
    'v5/encounters/studies/s1097.py',
    'v5/encounters/studies/s1098.json',
    'v5/encounters/studies/s1098.py',
    'v5/encounters/studies/s1099.json',
    'v5/encounters/studies/s1099.py',
    'v5/encounters/studies/s1100.json',
    'v5/encounters/studies/s1100.py',
    'v5/encounters/studies/s1101.json',
    'v5/encounters/studies/s1101.py',
    'v5/encounters/studies/s1102.json',
    'v5/encounters/studies/s1102.py',
    'v5/encounters/studies/s1103.json',
    'v5/encounters/studies/s1103.py',
    'v5/encounters/studies/s1104.json',
    'v5/encounters/studies/s1104.py',
    'v5/encounters/studies/s1105.json',
    'v5/encounters/studies/s1105.py',
    'v5/transit/LIMITS.md',
    'v5/transit/README.md',
    'v5/transit/check.py',
    'v5/transit/cpu.csv',
    'v5/transit/data.json',
    'v5/transit/field.cpp',
    'v5/transit/index.html',
    'v5/selection/check.py',
    'v5/selection/checksums.json',
    'v5/selection/index.html',
    'v5/selection/records.json',
    'v5/selection/summary.json',
    'v5/memory/check.py',
    'v5/memory/index.html',
    'v5/memory/order.json',
    'v5/memory/probe.json',
    'v5/memory/summary.json',
    'v5/encounters/studies/s947.json',
    'v5/encounters/studies/s947.py',
    'v5/encounters/studies/s948.json',
    'v5/encounters/studies/s948.py',
    'v5/encounters/studies/s949.json',
    'v5/encounters/studies/s949.py',
    'v5/encounters/studies/s950.json',
    'v5/encounters/studies/s950.py',
    'v5/encounters/studies/s951.json',
    'v5/encounters/studies/s951.py',
    'v5/encounters/studies/s952.json',
    'v5/encounters/studies/s952.py',
    'v5/encounters/studies/s953.json',
    'v5/encounters/studies/s953.py',
    'v5/encounters/studies/s954.json',
    'v5/encounters/studies/s954.py',
    'v5/encounters/studies/s955.json',
    'v5/encounters/studies/s955.py',
    'v5/encounters/studies/s956.json',
    'v5/encounters/studies/s956.py',
    'v5/encounters/studies/s957.json',
    'v5/encounters/studies/s957.py',
    'v5/encounters/studies/s958.json',
    'v5/encounters/studies/s958.py',
    'v5/encounters/studies/s959.json',
    'v5/encounters/studies/s959.py',
    'v5/encounters/studies/s960.json',
    'v5/encounters/studies/s960.py',
    'v5/encounters/studies/s961.json',
    'v5/encounters/studies/s961.py',
    'v5/encounters/studies/s962.json',
    'v5/encounters/studies/s962.py',
    'v5/encounters/studies/s963.json',
    'v5/encounters/studies/s963.py',
    'v5/encounters/studies/s964.json',
    'v5/encounters/studies/s964.py',
    'v5/encounters/studies/s965.json',
    'v5/encounters/studies/s965.py',
    'v5/encounters/studies/s966.json',
    'v5/encounters/studies/s966.py',
    'v5/encounters/studies/s967.json',
    'v5/encounters/studies/s967.py',
    'v5/encounters/studies/s968.json',
    'v5/encounters/studies/s968.py',
    'v5/encounters/studies/s969.json',
    'v5/encounters/studies/s969.py',
    'v5/encounters/studies/s970.json',
    'v5/encounters/studies/s970.py',
    'v5/encounters/studies/s971.json',
    'v5/encounters/studies/s971.py',
    'v5/encounters/studies/s972.json',
    'v5/encounters/studies/s972.py',
    'v5/encounters/studies/s973.json',
    'v5/encounters/studies/s973.py',
    'v5/encounters/studies/s974.json',
    'v5/encounters/studies/s974.py',
    'v5/encounters/studies/s975.json',
    'v5/encounters/studies/s975.py',
    'v5/response/check.py',
    'v5/response/index.html',
    'v5/response/inputs.json',
    'v5/response/mirror.json',
    'v5/response/pairs.json',
    'v5/response/result.json',
    'v5/response/reverse.json',
    'v5/response/source-digests.json',
    'v5/response/turns.json',
    'v5/environment/records/residence.json',
    'v5/environment/records/diagnostic.json',
    'v5/encounters/studies/s918.py',
    'v5/encounters/studies/s918.json',
    'v5/BLIND/origin.md',
    'v5/BLIND/transfer/README.md',
    'v5/BLIND/transfer/check.py',
    'v5/BLIND/transfer/runs.json',
    'v5/BLIND/transfer/windows.json',
    'v5/BLIND/variation/README.md',
    'v5/BLIND/variation/apertures.json',
    'v5/BLIND/variation/check.py',
    'v5/BLIND/variation/edges.json',
    'v5/BLIND/variation/radial.py',
    'v5/BLIND/variation/samples.json',
    'v5/BLIND_START/origin.md',
    'v5/BLIND_START/transfer.md',
    'v5/BLIND_START/variation.md',
    'v5/encounters/studies/s872.json',
    'v5/encounters/studies/s872.py',
    'v5/encounters/studies/s873.json',
    'v5/encounters/studies/s873.py',
    'v5/encounters/studies/s874.json',
    'v5/encounters/studies/s874.py',
    'v5/encounters/studies/s875.json',
    'v5/encounters/studies/s875.py',
    'v5/encounters/studies/s876.json',
    'v5/encounters/studies/s876.py',
    'v5/encounters/studies/s877.json',
    'v5/encounters/studies/s877.py',
    'v5/encounters/studies/s878.json',
    'v5/encounters/studies/s878.py',
    'v5/encounters/studies/s879.json',
    'v5/encounters/studies/s879.py',
    'v5/encounters/studies/s880.json',
    'v5/encounters/studies/s880.py',
    'v5/encounters/studies/s881.json',
    'v5/encounters/studies/s881.py',
    'v5/encounters/studies/s882.json',
    'v5/encounters/studies/s882.py',
    'v5/encounters/studies/s883.json',
    'v5/encounters/studies/s883.py',
    'v5/encounters/studies/s884.json',
    'v5/encounters/studies/s884.py',
    'v5/encounters/studies/s885.json',
    'v5/encounters/studies/s885.py',
    'v5/encounters/studies/s886.json',
    'v5/encounters/studies/s886.py',
    'v5/encounters/studies/s887.json',
    'v5/encounters/studies/s887.py',
    'v5/encounters/studies/s888.json',
    'v5/encounters/studies/s888.py',
    'v5/encounters/studies/s889.json',
    'v5/encounters/studies/s889.py',
    'v5/encounters/studies/s890.json',
    'v5/encounters/studies/s890.py',
    'v5/encounters/studies/s891.json',
    'v5/encounters/studies/s891.py',
    'v5/encounters/studies/s892.json',
    'v5/encounters/studies/s892.py',
    'v5/encounters/studies/s893.json',
    'v5/encounters/studies/s893.py',
    'v5/encounters/studies/s894.json',
    'v5/encounters/studies/s894.py',
    'v5/encounters/studies/s895.json',
    'v5/encounters/studies/s895.py',
    'v5/encounters/studies/s896.json',
    'v5/encounters/studies/s896.py',
    'v5/encounters/studies/s897.json',
    'v5/encounters/studies/s897.py',
    'v5/encounters/studies/s898.json',
    'v5/encounters/studies/s898.py',
    'v5/encounters/studies/s899.json',
    'v5/encounters/studies/s899.py',
    'v5/encounters/studies/s900.json',
    'v5/encounters/studies/s900.py',
    'v5/encounters/studies/s901.json',
    'v5/encounters/studies/s901.py',
    'v5/encounters/studies/s902.json',
    'v5/encounters/studies/s902.py',
    'v5/encounters/studies/s903.json',
    'v5/encounters/studies/s903.py',
    'v5/encounters/studies/s904.json',
    'v5/encounters/studies/s904.py',
    'v5/encounters/studies/s905.json',
    'v5/encounters/studies/s905.py',
    'v5/encounters/studies/s906.json',
    'v5/encounters/studies/s906.py',
    'v5/encounters/studies/s907.json',
    'v5/encounters/studies/s907.py',
    'v5/encounters/studies/s908.json',
    'v5/encounters/studies/s908.py',
    'v5/encounters/studies/s909.json',
    'v5/encounters/studies/s909.py',
    'v5/encounters/studies/s910.json',
    'v5/encounters/studies/s910.py',
    'v5/encounters/studies/s911.json',
    'v5/encounters/studies/s911.py',
    'v5/encounters/studies/s912.json',
    'v5/encounters/studies/s912.py',
    'v5/encounters/studies/s913.json',
    'v5/encounters/studies/s913.py',
    'v5/encounters/studies/s914.json',
    'v5/encounters/studies/s914.py',
    'v5/encounters/studies/s915.json',
    'v5/encounters/studies/s915.py',
    'v5/encounters/studies/s916.json',
    'v5/encounters/studies/s916.py',
    'v5/encounters/studies/s917.json',
    'v5/encounters/studies/s917.py',
    'v5/environment/COMPARISON.md',
    'v5/environment/EVIDENCE.md',
    'v5/environment/README.md',
    'v5/environment/audit.py',
    'v5/environment/check.py',
    'v5/environment/data/comparison.json',
    'v5/environment/data/inputs194.json',
    'v5/environment/data/pilot.json',
    'v5/environment/data/shape.json',
    'v5/environment/data/sky194.json',
    'v5/environment/distances.py',
    'v5/environment/index.html',
    'v5/environment/measure.py',
    'v5/environment/records/a12_down.json',
    'v5/environment/records/a12_still.json',
    'v5/environment/records/a12_up.json',
    'v5/environment/records/a15_down.json',
    'v5/environment/records/a15_still.json',
    'v5/environment/records/a15_up.json',
    'v5/environment/records/column.json',
    'v5/environment/records/o5s_base_256.json',
    'v5/environment/records/o5s_base_272.json',
    'v5/environment/records/o5s_flip435_256.json',
    'v5/environment/records/o5s_flip435_272.json',
    'v5/environment/records/o5s_full435_256.json',
    'v5/environment/records/o5s_full435_272.json',
    'v5/environment/records/o5s_solo435_256.json',
    'v5/environment/records/o5s_solo435_272.json',
    'v5/environment/records/origins.json',
    'v5/environment/records/probe.json',
    'v5/environment/records/shell.json',
    'v5/environment/records/survey.json',
    'v5/environment/result.json',
    'v5/environment/shape.py',

    'v5/encounters/studies/s853.json',
    'v5/encounters/studies/s853.py',
    'v5/encounters/studies/s854.json',
    'v5/encounters/studies/s854.py',
    'v5/encounters/studies/s855.json',
    'v5/encounters/studies/s855.py',
    'v5/encounters/studies/s856.json',
    'v5/encounters/studies/s856.py',
    'v5/encounters/studies/s857.json',
    'v5/encounters/studies/s857.py',
    'v5/encounters/studies/s858.json',
    'v5/encounters/studies/s858.py',
    'v5/encounters/studies/s859.json',
    'v5/encounters/studies/s859.py',
    'v5/encounters/studies/s860.json',
    'v5/encounters/studies/s860.py',
    'v5/encounters/studies/s861.json',
    'v5/encounters/studies/s861.py',
    'v5/encounters/studies/s862.json',
    'v5/encounters/studies/s862.py',
    'v5/encounters/studies/s863.json',
    'v5/encounters/studies/s863.py',
    'v5/encounters/studies/s864.json',
    'v5/encounters/studies/s864.py',
    'v5/encounters/studies/s865.json',
    'v5/encounters/studies/s865.py',
    'v5/encounters/studies/s866.json',
    'v5/encounters/studies/s866.py',
    'v5/encounters/studies/s867.json',
    'v5/encounters/studies/s867.py',
    'v5/encounters/studies/s868.json',
    'v5/encounters/studies/s868.py',
    'v5/encounters/studies/s869.json',
    'v5/encounters/studies/s869.py',
    'v5/encounters/studies/s870.json',
    'v5/encounters/studies/s870.py',
    'v5/encounters/studies/s871.json',
    'v5/encounters/studies/s871.py',
    'v5/lineage/prepare.py',
    'v5/BLIND_START/flux.md',
    'v5/BLIND_START/layer.md',
    'v5/BLIND_START/pair.md',
    'v5/STATUS.md',
    'v5/check_edition.py',
    'v5/edition.json',
    'v5/encounters/studies/s847.json',
    'v5/encounters/studies/s847.py',
    'v5/encounters/studies/s848.json',
    'v5/encounters/studies/s848.py',
    'v5/encounters/studies/s849.json',
    'v5/encounters/studies/s849.py',
    'v5/encounters/studies/s850.json',
    'v5/encounters/studies/s850.py',
    'v5/encounters/studies/s851.json',
    'v5/encounters/studies/s851.py',
    'v5/encounters/studies/s852.json',
    'v5/encounters/studies/s852.py',
    'v5/encounters/studies/s804.json',
    'v5/encounters/studies/s804.py',
    'v5/encounters/studies/s805.json',
    'v5/encounters/studies/s805.py',
    'v5/encounters/studies/s806.json',
    'v5/encounters/studies/s806.py',
    'v5/encounters/studies/s807.json',
    'v5/encounters/studies/s807.py',
    'v5/encounters/studies/s808.json',
    'v5/encounters/studies/s808.py',
    'v5/encounters/studies/s809.json',
    'v5/encounters/studies/s809.py',
    'v5/encounters/studies/s810.json',
    'v5/encounters/studies/s810.py',
    'v5/encounters/studies/s811.json',
    'v5/encounters/studies/s811.py',
    'v5/encounters/studies/s812.json',
    'v5/encounters/studies/s812.py',
    'v5/encounters/studies/s813.json',
    'v5/encounters/studies/s813.py',
    'v5/encounters/studies/s814.json',
    'v5/encounters/studies/s814.py',
    'v5/encounters/studies/s815.json',
    'v5/encounters/studies/s815.py',
    'v5/encounters/studies/s816.json',
    'v5/encounters/studies/s816.py',
    'v5/encounters/studies/s817.json',
    'v5/encounters/studies/s817.py',
    'v5/encounters/studies/s818.json',
    'v5/encounters/studies/s818.py',
    'v5/encounters/studies/s819.json',
    'v5/encounters/studies/s819.py',
    'v5/encounters/studies/s820.json',
    'v5/encounters/studies/s820.py',
    'v5/encounters/studies/s821.json',
    'v5/encounters/studies/s821.py',
    'v5/encounters/studies/s822.json',
    'v5/encounters/studies/s822.py',
    'v5/encounters/studies/s823.json',
    'v5/encounters/studies/s823.py',
    'v5/encounters/studies/s824.json',
    'v5/encounters/studies/s824.py',
    'v5/encounters/studies/s825.json',
    'v5/encounters/studies/s825.py',
    'v5/encounters/studies/s826.json',
    'v5/encounters/studies/s826.py',
    'v5/encounters/studies/s827.json',
    'v5/encounters/studies/s827.py',
    'v5/encounters/studies/s828.json',
    'v5/encounters/studies/s828.py',
    'v5/encounters/studies/s829.json',
    'v5/encounters/studies/s829.py',
    'v5/encounters/studies/s830.json',
    'v5/encounters/studies/s830.py',
    'v5/encounters/studies/s831.json',
    'v5/encounters/studies/s831.py',
    'v5/encounters/studies/s832.json',
    'v5/encounters/studies/s832.py',
    'v5/encounters/studies/s833.json',
    'v5/encounters/studies/s833.py',
    'v5/encounters/studies/s834.json',
    'v5/encounters/studies/s834.py',
    'v5/encounters/studies/s835.json',
    'v5/encounters/studies/s835.py',
    'v5/encounters/studies/s836.json',
    'v5/encounters/studies/s836.py',
    'v5/encounters/studies/s837.json',
    'v5/encounters/studies/s837.py',
    'v5/encounters/studies/s838.json',
    'v5/encounters/studies/s838.py',
    'v5/encounters/studies/s839.json',
    'v5/encounters/studies/s839.py',
    'v5/encounters/studies/s840.json',
    'v5/encounters/studies/s840.py',
    'v5/encounters/studies/s841.json',
    'v5/encounters/studies/s841.py',
    'v5/encounters/studies/s842.json',
    'v5/encounters/studies/s842.py',
    'v5/encounters/studies/s843.json',
    'v5/encounters/studies/s843.py',
    'v5/encounters/studies/s844.json',
    'v5/encounters/studies/s844.py',
    'v5/encounters/studies/s845.json',
    'v5/encounters/studies/s845.py',
    'v5/encounters/studies/s846.json',
    'v5/encounters/studies/s846.py',
    'v5/lineage/METHOD.md',
    'v5/lineage/README.md',
    'v5/lineage/check.py',
    'v5/lineage/forms.json',
    'v5/lineage/index.html',
    'v5/lineage/observations.json',
    'v5/lineage/passports.json',
    'v5/reproduce.py',
    'reproduce.py',
    'v5/encounters/studies/s799.json',
    'v5/encounters/studies/s799.py',
    'v5/encounters/studies/s800.json',
    'v5/encounters/studies/s800.py',
    'v5/encounters/studies/s801.json',
    'v5/encounters/studies/s801.py',
    'v5/encounters/studies/s802.json',
    'v5/encounters/studies/s802.py',
    'v5/encounters/studies/s803.json',
    'v5/encounters/studies/s803.py',
    'v5/reproduction/EVIDENCE.md',
    'v5/reproduction/README.md',
    'v5/reproduction/audit.py',
    'v5/reproduction/collision-o4.png',
    'v5/reproduction/enclosures.json',
    'v5/reproduction/engine.py',
    'v5/reproduction/lines.py',
    'v5/reproduction/linked-pair.png',
    'v5/reproduction/matched.png',
    'v5/reproduction/meridian.py',
    'v5/reproduction/preparations.json',
    'v5/reproduction/pulse.cpp',
    'v5/reproduction/response.json',
    'v5/reproduction/ring.png',
    'v5/reproduction/small.json',
    'v5/reproduction/source-hashes.json',
    'v5/reproduction/split.py',
    'v5/reproduction/trefoil.png',
    'v5/reproduction/trial.cpp',
    'v5/reproduction/twins.py',
    'v5/reproduction/windows.json',
    'v5/diversity/DERIVATION.md',
    'v5/diversity/README.md',
    'v5/diversity/atlas.png',
    'v5/diversity/birth.json',
    'v5/diversity/catalog.json',
    'v5/diversity/check.py',
    'v5/diversity/coats.json',
    'v5/diversity/contrast.json',
    'v5/diversity/five.json',
    'v5/diversity/index.html',
    'v5/diversity/limits.json',
    'v5/diversity/matched.json',
    'v5/diversity/order.json',
    'v5/diversity/paths.json',
    'v5/diversity/planes.json',
    'v5/diversity/provenance.json',
    'v5/diversity/question.md',
    'v5/encounters/studies/geometry.py',
    'v5/encounters/studies/s768.json',
    'v5/encounters/studies/s768.py',
    'v5/encounters/studies/s769.json',
    'v5/encounters/studies/s769.py',
    'v5/encounters/studies/s770.json',
    'v5/encounters/studies/s770.py',
    'v5/encounters/studies/s771.json',
    'v5/encounters/studies/s771.py',
    'v5/encounters/studies/s772.json',
    'v5/encounters/studies/s772.py',
    'v5/encounters/studies/s773.json',
    'v5/encounters/studies/s773.py',
    'v5/encounters/studies/s774.json',
    'v5/encounters/studies/s774.py',
    'v5/encounters/studies/s775.json',
    'v5/encounters/studies/s775.py',
    'v5/encounters/studies/s776.json',
    'v5/encounters/studies/s776.py',
    'v5/encounters/studies/s777.json',
    'v5/encounters/studies/s777.py',
    'v5/encounters/studies/s778.json',
    'v5/encounters/studies/s778.py',
    'v5/encounters/studies/s779.json',
    'v5/encounters/studies/s779.py',
    'v5/encounters/studies/s780.json',
    'v5/encounters/studies/s780.py',
    'v5/encounters/studies/s781.json',
    'v5/encounters/studies/s781.py',
    'v5/encounters/studies/s782.json',
    'v5/encounters/studies/s782.py',
    'v5/encounters/studies/s783.json',
    'v5/encounters/studies/s783.py',
    'v5/encounters/studies/s784.json',
    'v5/encounters/studies/s784.py',
    'v5/encounters/studies/s785.json',
    'v5/encounters/studies/s785.py',
    'v5/encounters/studies/s786.json',
    'v5/encounters/studies/s786.py',
    'v5/encounters/studies/s787.json',
    'v5/encounters/studies/s787.py',
    'v5/encounters/studies/s788.json',
    'v5/encounters/studies/s788.py',
    'v5/encounters/studies/s789.json',
    'v5/encounters/studies/s789.py',
    'v5/encounters/studies/s790.json',
    'v5/encounters/studies/s790.py',
    'v5/encounters/studies/s791.json',
    'v5/encounters/studies/s791.py',
    'v5/encounters/studies/s792.json',
    'v5/encounters/studies/s792.py',
    'v5/encounters/studies/s793.json',
    'v5/encounters/studies/s793.py',
    'v5/encounters/studies/s794.json',
    'v5/encounters/studies/s794.py',
    'v5/encounters/studies/s795.json',
    'v5/encounters/studies/s795.py',
    'v5/encounters/studies/s796.json',
    'v5/encounters/studies/s796.py',
    'v5/encounters/studies/s797.json',
    'v5/encounters/studies/s797.py',
    'v5/encounters/studies/s798.json',
    'v5/encounters/studies/s798.py',
    'v5/encounters/DERIVATION.md',
    'v5/encounters/INDEX.md',
    'v5/encounters/O2-200.json',
    'v5/encounters/O2-240.json',
    'v5/encounters/O3-240.json',
    'v5/encounters/O3-288.json',
    'v5/encounters/O4-240.json',
    'v5/encounters/O4-288.json',
    'v5/encounters/README.md',
    'v5/encounters/REPLAY.md',
    'v5/encounters/check.py',
    'v5/encounters/compact-240.json',
    'v5/encounters/compact-288.json',
    'v5/encounters/control-240.json',
    'v5/encounters/control-288.json',
    'v5/encounters/depth-240.json',
    'v5/encounters/depth.json',
    'v5/encounters/kick.json',
    'v5/encounters/layers.json',
    'v5/encounters/limits.json',
    'v5/encounters/line-link.json',
    'v5/encounters/linked-128.json',
    'v5/encounters/linked-160.json',
    'v5/encounters/medium-240.json',
    'v5/encounters/medium-288.json',
    'v5/encounters/origins.json',
    'v5/encounters/phase-trials.json',
    'v5/encounters/placement.json',
    'v5/encounters/pulse29.json',
    'v5/encounters/question.md',
    'v5/encounters/reference-240.json',
    'v5/encounters/reference-288.json',
    'v5/encounters/release29.json',
    'v5/encounters/replay.py',
    'v5/encounters/studies/bounds.py',
    'v5/encounters/studies/index.json',
    'v5/encounters/studies/s725.json',
    'v5/encounters/studies/s725.py',
    'v5/encounters/studies/s726.json',
    'v5/encounters/studies/s726.py',
    'v5/encounters/studies/s727.json',
    'v5/encounters/studies/s727.py',
    'v5/encounters/studies/s728.json',
    'v5/encounters/studies/s728.py',
    'v5/encounters/studies/s729.json',
    'v5/encounters/studies/s729.py',
    'v5/encounters/studies/s730.json',
    'v5/encounters/studies/s730.py',
    'v5/encounters/studies/s731.json',
    'v5/encounters/studies/s731.py',
    'v5/encounters/studies/s732.json',
    'v5/encounters/studies/s732.py',
    'v5/encounters/studies/s733.json',
    'v5/encounters/studies/s733.py',
    'v5/encounters/studies/s734.json',
    'v5/encounters/studies/s734.py',
    'v5/encounters/studies/s735.json',
    'v5/encounters/studies/s735.py',
    'v5/encounters/studies/s736.json',
    'v5/encounters/studies/s736.py',
    'v5/encounters/studies/s737.json',
    'v5/encounters/studies/s737.py',
    'v5/encounters/studies/s738.json',
    'v5/encounters/studies/s738.py',
    'v5/encounters/studies/s739.json',
    'v5/encounters/studies/s739.py',
    'v5/encounters/studies/s740.json',
    'v5/encounters/studies/s740.py',
    'v5/encounters/studies/s741.json',
    'v5/encounters/studies/s741.py',
    'v5/encounters/studies/s742.json',
    'v5/encounters/studies/s742.py',
    'v5/encounters/studies/s743.json',
    'v5/encounters/studies/s743.py',
    'v5/encounters/studies/s744.json',
    'v5/encounters/studies/s744.py',
    'v5/encounters/studies/s745.json',
    'v5/encounters/studies/s745.py',
    'v5/encounters/studies/s746.json',
    'v5/encounters/studies/s746.py',
    'v5/encounters/studies/s747.json',
    'v5/encounters/studies/s747.py',
    'v5/encounters/studies/s748.json',
    'v5/encounters/studies/s748.py',
    'v5/encounters/studies/s749.json',
    'v5/encounters/studies/s749.py',
    'v5/encounters/studies/s750.json',
    'v5/encounters/studies/s750.py',
    'v5/encounters/studies/s751.json',
    'v5/encounters/studies/s751.py',
    'v5/encounters/studies/s752.json',
    'v5/encounters/studies/s752.py',
    'v5/encounters/studies/s753.json',
    'v5/encounters/studies/s753.py',
    'v5/encounters/studies/s754.json',
    'v5/encounters/studies/s754.py',
    'v5/encounters/studies/s755.json',
    'v5/encounters/studies/s755.py',
    'v5/encounters/studies/s756.json',
    'v5/encounters/studies/s756.py',
    'v5/encounters/studies/s757.json',
    'v5/encounters/studies/s757.py',
    'v5/encounters/studies/s758.json',
    'v5/encounters/studies/s758.py',
    'v5/encounters/studies/s759.json',
    'v5/encounters/studies/s759.py',
    'v5/encounters/studies/s760.json',
    'v5/encounters/studies/s760.py',
    'v5/encounters/studies/s761.json',
    'v5/encounters/studies/s761.py',
    'v5/encounters/studies/s762.json',
    'v5/encounters/studies/s762.py',
    'v5/encounters/studies/s763.json',
    'v5/encounters/studies/s763.py',
    'v5/encounters/studies/s764.json',
    'v5/encounters/studies/s764.py',
    'v5/encounters/studies/s765.json',
    'v5/encounters/studies/s765.py',
    'v5/encounters/studies/s766.json',
    'v5/encounters/studies/s766.py',
    'v5/encounters/studies/s767.json',
    'v5/encounters/studies/s767.py',
    'v5/encounters/viewer.html',
    'v5/ADDITIONAL_ASSUMPTIONS.md',
    'v5/ASK.md',
    'v5/BLIND/base/profile_check.py',
    'v5/BLIND_START/0.2.md',
    'v5/BLIND_START/1.1.md',
    'v5/BLIND_START/10.1.md',
    'v5/BLIND_START/2.1.md',
    'v5/BLIND_START/2.5.md',
    'v5/BLIND_START/3.1.md',
    'v5/BLIND_START/4.1.md',
    'v5/BLIND_START/5.1.md',
    'v5/BLIND_START/6.1.md',
    'v5/BLIND_START/7.1.md',
    'v5/BLIND_START/8.1.md',
    'v5/BLIND_START/9.1.md',
    'v5/BLIND_START/README.md',
    'v5/BLIND_START/ring.md',
    'v5/NOTATION.md',
    'v5/REPRODUCIBILITY.md',
    'v5/ask.py',
    'v5/check_reader.py',
    'v5/reproduction.json',
    "lab/build.py", "lab/index.html", "lab/template.html",
    *GUIDE_DOCS, "guide/figures.py", "guide/flight.svg", "guide/wave.svg",
    'v5/ASSUMPTIONS.md',
    'v5/BENCHMARKS.md',
    'v5/BLIND/00-field.md',
    'v5/BLIND/01-medium.md',
    'v5/BLIND/02-waves.md',
    'v5/BLIND/03-cells.md',
    'v5/BLIND/04-layers.md',
    'v5/BLIND/05-tubes.md',
    'v5/BLIND/06-rings.md',
    'v5/BLIND/07-hopf.md',
    'v5/BLIND/08-assemblies.md',
    'v5/BLIND/09-encounters.md',
    'v5/BLIND/10-tests.md',
    'v5/BLIND/DEPENDENCIES.md',
    'v5/BLIND/DERIVE.md',
    'v5/BLIND/FIELDS.md',
    'v5/BLIND/README.md',
    'v5/BLIND/SHA256SUMS',
    'v5/BLIND/axis/README.md',
    'v5/BLIND/axis/check_combine.py',
    'v5/BLIND/axis/clean_read.py',
    'v5/BLIND/axis/combine.py',
    'v5/BLIND/axis/combine_bounds.json',
    'v5/BLIND/axis/combine_proof.py',
    'v5/BLIND/axis/combine_read.py',
    'v5/BLIND/axis/combine_run.py',
    'v5/BLIND/axis/combined.json',
    'v5/BLIND/axis/forward.py',
    'v5/BLIND/axis/isolated.py',
    'v5/BLIND/axis/meridian.cpp',
    'v5/BLIND/axis/pulse_bound.cpp',
    'v5/BLIND/axis/pulse_read.py',
    'v5/BLIND/axis_check.py',
    'v5/BLIND/base/CORE.md',
    'v5/BLIND/base/NUMERICS.md',
    'v5/BLIND/base/README.md',
    'v5/BLIND/base/derive.py',
    'v5/BLIND/base/test.py',
    'v5/BLIND/base/test_algebra.py',
    'v5/BLIND/base/values.json',
    'v5/BLIND/books/00-field.md',
    'v5/BLIND/books/01-medium.md',
    'v5/BLIND/books/02-waves.md',
    'v5/BLIND/books/03-cells.md',
    'v5/BLIND/books/04-layers.md',
    'v5/BLIND/books/05-tubes.md',
    'v5/BLIND/books/06-rings.md',
    'v5/BLIND/books/07-hopf.md',
    'v5/BLIND/books/08-assemblies.md',
    'v5/BLIND/books/09-encounters.md',
    'v5/BLIND/books/10-tests.md',
    'v5/BLIND/books/README.md',
    'v5/BLIND/books/contents.json',
    'v5/BLIND/circulation/README.md',
    'v5/BLIND/circulation/cell.py',
    'v5/BLIND/circulation/contrast.json',
    'v5/BLIND/circulation/more.json',
    'v5/BLIND/circulation/more649.json',
    'v5/BLIND/circulation/observer.py',
    'v5/BLIND/circulation/periodic.json',
    'v5/BLIND/circulation/periodic.py',
    'v5/BLIND/circulation/repeat.py',
    'v5/BLIND/circulation/s644.json',
    'v5/BLIND/circulation/s644.py',
    'v5/BLIND/circulation/s645.json',
    'v5/BLIND/circulation/s645.py',
    'v5/BLIND/circulation/s646.json',
    'v5/BLIND/circulation/s646.py',
    'v5/BLIND/circulation/s647.json',
    'v5/BLIND/circulation/s647.py',
    'v5/BLIND/circulation/s648.json',
    'v5/BLIND/circulation/s648.py',
    'v5/BLIND/circulation/s649.json',
    'v5/BLIND/circulation/s649.py',
    'v5/BLIND/circulation/s650.json',
    'v5/BLIND/circulation/s650.py',
    'v5/BLIND/circulation/seam.json',
    'v5/BLIND/circulation/strips.cpp',
    'v5/BLIND/circulation/strips.json',
    'v5/BLIND/circulation/strips.py',
    'v5/BLIND/circulation/turn.py',
    'v5/BLIND/continuation.md',
    'v5/BLIND/cuts.json',
    'v5/BLIND/exchange.py',
    'v5/BLIND/feedback/README.md',
    'v5/BLIND/feedback/cutoff.json',
    'v5/BLIND/feedback/excluded.json',
    'v5/BLIND/feedback/kicks.json',
    'v5/BLIND/feedback/layer.json',
    'v5/BLIND/feedback/loop.json',
    'v5/BLIND/feedback/modes.json',
    'v5/BLIND/feedback/pulse.json',
    'v5/BLIND/feedback/read.py',
    'v5/BLIND/feedback/repeat.py',
    'v5/BLIND/feedback/s623.json',
    'v5/BLIND/feedback/s623.py',
    'v5/BLIND/feedback/s624.json',
    'v5/BLIND/feedback/s624.py',
    'v5/BLIND/feedback/s625.json',
    'v5/BLIND/feedback/s625.py',
    'v5/BLIND/feedback/s626.json',
    'v5/BLIND/feedback/s626.py',
    'v5/BLIND/feedback/s627.json',
    'v5/BLIND/feedback/s627.py',
    'v5/BLIND/feedback/shape.json',
    'v5/BLIND/feedback/three.json',
    'v5/BLIND/feedback/trace.json',
    'v5/BLIND/field_check.py',
    'v5/BLIND/field_samples.json',
    'v5/BLIND/from_root.py',
    'v5/BLIND/intervals.json',
    'v5/BLIND/limits/README.md',
    'v5/BLIND/limits/apertures.json',
    'v5/BLIND/limits/check.py',
    'v5/BLIND/limits/crossings.json',
    'v5/BLIND/limits/cutoffs.json',
    'v5/BLIND/limits/disks.json',
    'v5/BLIND/limits/evolve.py',
    'v5/BLIND/limits/inverse.py',
    'v5/BLIND/limits/launch.json',
    'v5/BLIND/limits/repeat.py',
    'v5/BLIND/limits/s628.json',
    'v5/BLIND/limits/s628.py',
    'v5/BLIND/limits/s629.json',
    'v5/BLIND/limits/s629.py',
    'v5/BLIND/limits/s630.json',
    'v5/BLIND/limits/s630.py',
    'v5/BLIND/limits/s631.json',
    'v5/BLIND/limits/s631.py',
    'v5/BLIND/limits/s632.json',
    'v5/BLIND/limits/s632.py',
    'v5/BLIND/limits/s633.json',
    'v5/BLIND/limits/s633.py',
    'v5/BLIND/limits/s634.json',
    'v5/BLIND/limits/s634.py',
    'v5/BLIND/limits/s635.json',
    'v5/BLIND/limits/s635.py',
    'v5/BLIND/limits/s636.json',
    'v5/BLIND/limits/s636.py',
    'v5/BLIND/limits/s637.json',
    'v5/BLIND/limits/s637.py',
    'v5/BLIND/limits/s638.json',
    'v5/BLIND/limits/s638.py',
    'v5/BLIND/limits/s639.json',
    'v5/BLIND/limits/s639.py',
    'v5/BLIND/limits/s640.json',
    'v5/BLIND/limits/s640.py',
    'v5/BLIND/limits/s641.json',
    'v5/BLIND/limits/s641.py',
    'v5/BLIND/limits/s642.json',
    'v5/BLIND/limits/s642.py',
    'v5/BLIND/limits/s643.json',
    'v5/BLIND/limits/s643.py',
    'v5/BLIND/limits/step.cpp',
    'v5/BLIND/limits/windows.json',
    'v5/BLIND/modes.json',
    'v5/BLIND/motion/README.md',
    'v5/BLIND/motion/jr-osc.json',
    'v5/BLIND/motion/jr-recross.json',
    'v5/BLIND/motion/jr_cross.py',
    'v5/BLIND/motion/jr_curve.py',
    'v5/BLIND/motion/jr_follow.py',
    'v5/BLIND/motion/jr_index.py',
    'v5/BLIND/motion/jr_live.py',
    'v5/BLIND/motion/jr_mode.py',
    'v5/BLIND/motion/jr_osc.py',
    'v5/BLIND/motion/jr_passage.py',
    'v5/BLIND/motion/jr_recross.py',
    'v5/BLIND/motion/jr_seed.py',
    'v5/BLIND/motion/jr_spectrum.py',
    'v5/BLIND/motion/jr_tail.py',
    'v5/BLIND/motion/open_jr.py',
    'v5/BLIND/motion/regenerate.py',
    'v5/BLIND/observations.json',
    'v5/BLIND/outcomes.py',
    'v5/BLIND/paths.json',
    'v5/BLIND/rebuild/README.md',
    'v5/BLIND/rebuild/inputs.json',
    'v5/BLIND/rebuild/rebuild.py',
    'v5/BLIND/rebuild/s604.json',
    'v5/BLIND/rebuild/s604.py',
    'v5/BLIND/rebuild/s605.json',
    'v5/BLIND/rebuild/s605.py',
    'v5/BLIND/rebuild/s606.json',
    'v5/BLIND/rebuild/s606.py',
    'v5/BLIND/rebuild/s607.json',
    'v5/BLIND/rebuild/s607.py',
    'v5/BLIND/rebuild/s608.json',
    'v5/BLIND/rebuild/s608.py',
    'v5/BLIND/rebuild/s609.json',
    'v5/BLIND/rebuild/s609.py',
    'v5/BLIND/rebuild/s610.json',
    'v5/BLIND/rebuild/s610.py',
    'v5/BLIND/rebuild/s611.json',
    'v5/BLIND/rebuild/s611.py',
    'v5/BLIND/rebuild/s612.json',
    'v5/BLIND/rebuild/s612.py',
    'v5/BLIND/rebuild/s613.json',
    'v5/BLIND/rebuild/s613.py',
    'v5/BLIND/rebuild/s614.json',
    'v5/BLIND/rebuild/s614.py',
    'v5/BLIND/rebuild/s615.json',
    'v5/BLIND/rebuild/s615.py',
    'v5/BLIND/rebuild/s616.json',
    'v5/BLIND/rebuild/s616.py',
    'v5/BLIND/rebuild/s617.json',
    'v5/BLIND/rebuild/s617.py',
    'v5/BLIND/rebuild/s618.json',
    'v5/BLIND/rebuild/s618.py',
    'v5/BLIND/rebuild/s619.json',
    'v5/BLIND/rebuild/s619.py',
    'v5/BLIND/rebuild/s620.json',
    'v5/BLIND/rebuild/s620.py',
    'v5/BLIND/rebuild/s621.json',
    'v5/BLIND/rebuild/s621.py',
    'v5/BLIND/rebuild/s622.json',
    'v5/BLIND/rebuild/s622.py',
    'v5/BLIND/recent.md',
    'v5/BLIND/records.md',
    'v5/BLIND/replay.py',
    'v5/BLIND/return_check.py',
    'v5/BLIND/returns.json',
    'v5/BLIND/studies.md',
    'v5/BLIND/studies/C.md',
    'v5/BLIND/studies/CI.md',
    'v5/BLIND/studies/CII.md',
    'v5/BLIND/studies/CIII.md',
    'v5/BLIND/studies/CIV.md',
    'v5/BLIND/studies/CIX.md',
    'v5/BLIND/studies/CV.md',
    'v5/BLIND/studies/CVI.md',
    'v5/BLIND/studies/CVII.md',
    'v5/BLIND/studies/CVIII.md',
    'v5/BLIND/studies/CX.md',
    'v5/BLIND/studies/CXI.md',
    'v5/BLIND/studies/CXII.md',
    'v5/BLIND/studies/CXIII.md',
    'v5/BLIND/studies/CXIV.md',
    'v5/BLIND/studies/CXV.md',
    'v5/BLIND/studies/CXVI.md',
    'v5/BLIND/studies/CXVII.md',
    'v5/BLIND/studies/CXVIII.md',
    'v5/BLIND/studies/L.md',
    'v5/BLIND/studies/LI.md',
    'v5/BLIND/studies/LII.md',
    'v5/BLIND/studies/LIII.md',
    'v5/BLIND/studies/LIV.md',
    'v5/BLIND/studies/LIX.md',
    'v5/BLIND/studies/LV.md',
    'v5/BLIND/studies/LVI.md',
    'v5/BLIND/studies/LVII.md',
    'v5/BLIND/studies/LVIII.md',
    'v5/BLIND/studies/LX.md',
    'v5/BLIND/studies/LXI.md',
    'v5/BLIND/studies/LXII.md',
    'v5/BLIND/studies/LXIII.md',
    'v5/BLIND/studies/LXIV.md',
    'v5/BLIND/studies/LXIX.md',
    'v5/BLIND/studies/LXV.md',
    'v5/BLIND/studies/LXVI.md',
    'v5/BLIND/studies/LXVII.md',
    'v5/BLIND/studies/LXVIII.md',
    'v5/BLIND/studies/LXX.md',
    'v5/BLIND/studies/LXXI.md',
    'v5/BLIND/studies/LXXII.md',
    'v5/BLIND/studies/LXXIII.md',
    'v5/BLIND/studies/LXXIV.md',
    'v5/BLIND/studies/LXXIX.md',
    'v5/BLIND/studies/LXXV.md',
    'v5/BLIND/studies/LXXVI.md',
    'v5/BLIND/studies/LXXVII.md',
    'v5/BLIND/studies/LXXVIII.md',
    'v5/BLIND/studies/LXXX.md',
    'v5/BLIND/studies/LXXXI.md',
    'v5/BLIND/studies/LXXXII.md',
    'v5/BLIND/studies/LXXXIII.md',
    'v5/BLIND/studies/LXXXIV.md',
    'v5/BLIND/studies/LXXXIX.md',
    'v5/BLIND/studies/LXXXV.md',
    'v5/BLIND/studies/LXXXVI.md',
    'v5/BLIND/studies/LXXXVII.md',
    'v5/BLIND/studies/LXXXVIII.md',
    'v5/BLIND/studies/XC.md',
    'v5/BLIND/studies/XCI.md',
    'v5/BLIND/studies/XCII.md',
    'v5/BLIND/studies/XCIII.md',
    'v5/BLIND/studies/XCIV.md',
    'v5/BLIND/studies/XCIX.md',
    'v5/BLIND/studies/XCV.md',
    'v5/BLIND/studies/XCVI.md',
    'v5/BLIND/studies/XCVII.md',
    'v5/BLIND/studies/XCVIII.md',
    'v5/BLIND/studies/XL.md',
    'v5/BLIND/studies/XLI.md',
    'v5/BLIND/studies/XLII.md',
    'v5/BLIND/studies/XLIII.md',
    'v5/BLIND/studies/XLIV.md',
    'v5/BLIND/studies/XLIX.md',
    'v5/BLIND/studies/XLV.md',
    'v5/BLIND/studies/XLVI.md',
    'v5/BLIND/studies/XLVII.md',
    'v5/BLIND/studies/XLVIII.md',
    'v5/BLIND/survey.py',
    'v5/BLIND/survival/651-data.json',
    'v5/BLIND/survival/652-data.json',
    'v5/BLIND/survival/653-data.json',
    'v5/BLIND/survival/654-data.json',
    'v5/BLIND/survival/655-data.json',
    'v5/BLIND/survival/655-first.json',
    'v5/BLIND/survival/656-data.json',
    'v5/BLIND/survival/657-data.json',
    'v5/BLIND/survival/658-data.json',
    'v5/BLIND/survival/659-data.json',
    'v5/BLIND/survival/659-first.json',
    'v5/BLIND/survival/660-data.json',
    'v5/BLIND/survival/661-data.json',
    'v5/BLIND/survival/662-data.json',
    'v5/BLIND/survival/663-data.json',
    'v5/BLIND/survival/663-first.json',
    'v5/BLIND/survival/664-data.json',
    'v5/BLIND/survival/665-data.json',
    'v5/BLIND/survival/666-data.json',
    'v5/BLIND/survival/667-data.json',
    'v5/BLIND/survival/668-data.json',
    'v5/BLIND/survival/669-data.json',
    'v5/BLIND/survival/670-data.json',
    'v5/BLIND/survival/671-data.json',
    'v5/BLIND/survival/672-data.json',
    'v5/BLIND/survival/673-data.json',
    'v5/BLIND/survival/674-data.json',
    'v5/BLIND/survival/675-data.json',
    'v5/BLIND/survival/676-data.json',
    'v5/BLIND/survival/677-data.json',
    'v5/BLIND/survival/677-first.json',
    'v5/BLIND/survival/678-data.json',
    'v5/BLIND/survival/679-data.json',
    'v5/BLIND/survival/679-extra.json',
    'v5/BLIND/survival/679-first.json',
    'v5/BLIND/survival/680-data.json',
    'v5/BLIND/survival/681-data.json',
    'v5/BLIND/survival/681-extra.json',
    'v5/BLIND/survival/682-data.json',
    'v5/BLIND/survival/682-extra.json',
    'v5/BLIND/survival/683-data.json',
    'v5/BLIND/survival/683-extra.json',
    'v5/BLIND/survival/684-data.json',
    'v5/BLIND/survival/685-data.json',
    'v5/BLIND/survival/686-data.json',
    'v5/BLIND/survival/687-data.json',
    'v5/BLIND/survival/688-data.json',
    'v5/BLIND/survival/689-data.json',
    'v5/BLIND/survival/690-data.json',
    'v5/BLIND/survival/691-data.json',
    'v5/BLIND/survival/692-data.json',
    'v5/BLIND/survival/693-data.json',
    'v5/BLIND/survival/693-first.json',
    'v5/BLIND/survival/694-data.json',
    'v5/BLIND/survival/694-first.json',
    'v5/BLIND/survival/695-data.json',
    'v5/BLIND/survival/696-data.json',
    'v5/BLIND/survival/696-first.json',
    'v5/BLIND/survival/697-data.json',
    'v5/BLIND/survival/698-data.json',
    'v5/BLIND/survival/699-data.json',
    'v5/BLIND/survival/700-data.json',
    'v5/BLIND/survival/700-first.json',
    'v5/BLIND/survival/701-data.json',
    'v5/BLIND/survival/702-data.json',
    'v5/BLIND/survival/703-data.json',
    'v5/BLIND/survival/704-data.json',
    'v5/BLIND/survival/705-data.json',
    'v5/BLIND/survival/706-data.json',
    'v5/BLIND/survival/706-first.json',
    'v5/BLIND/survival/706-sign.json',
    'v5/BLIND/survival/707-data.json',
    'v5/BLIND/survival/707-fine.json',
    'v5/BLIND/survival/707-weak.json',
    'v5/BLIND/survival/708-data.json',
    'v5/BLIND/survival/708-wrong-v.json',
    'v5/BLIND/survival/709-data.json',
    'v5/BLIND/survival/710-data.json',
    'v5/BLIND/survival/711-data.json',
    'v5/BLIND/survival/711-first.json',
    'v5/BLIND/survival/712-data.json',
    'v5/BLIND/survival/712-first.json',
    'v5/BLIND/survival/713-data.json',
    'v5/BLIND/survival/713-first.json',
    'v5/BLIND/survival/714-data.json',
    'v5/BLIND/survival/715-data.json',
    'v5/BLIND/survival/716-data.json',
    'v5/BLIND/survival/716-first.json',
    'v5/BLIND/survival/717-data.json',
    'v5/BLIND/survival/718-data.json',
    'v5/BLIND/survival/718-first.json',
    'v5/BLIND/survival/719-data.json',
    'v5/BLIND/survival/720-data.json',
    'v5/BLIND/survival/720-first.json',
    'v5/BLIND/survival/721-data.json',
    'v5/BLIND/survival/722-data.json',
    'v5/BLIND/survival/723-data.json',
    'v5/BLIND/survival/723-first.json',
    'v5/BLIND/survival/724-data.json',
    'v5/BLIND/survival/README.md',
    'v5/BLIND/survival/flight/README.md',
    'v5/BLIND/survival/flight/cases.json',
    'v5/BLIND/survival/flight/check.py',
    'v5/BLIND/survival/flight/comparison.json',
    'v5/BLIND/survival/flight/controls.json',
    'v5/BLIND/survival/flight/controls.py',
    'v5/BLIND/survival/flight/episodes.json',
    'v5/BLIND/survival/flight/episodes.py',
    'v5/BLIND/survival/flight/evolve.py',
    'v5/BLIND/survival/flight/geometry.json',
    'v5/BLIND/survival/flight/geometry.py',
    'v5/BLIND/survival/flight/inclination.json',
    'v5/BLIND/survival/flight/inclination.py',
    'v5/BLIND/survival/flight/later.json',
    'v5/BLIND/survival/flight/later.py',
    'v5/BLIND/survival/flight/limits.json',
    'v5/BLIND/survival/flight/limits.py',
    'v5/BLIND/survival/flight/operator_s2.py',
    'v5/BLIND/survival/flight/passages.json',
    'v5/BLIND/survival/flight/passages.py',
    'v5/BLIND/survival/flight/response.json',
    'v5/BLIND/survival/flight/response.py',
    'v5/BLIND/survival/flight/returns.json',
    'v5/BLIND/survival/flight/returns.py',
    'v5/BLIND/survival/flight/run.py',
    'v5/BLIND/survival/flight/start.json',
    'v5/BLIND/survival/observe.py',
    'v5/BLIND/survival/profile.py',
    'v5/BLIND/survival/profiles.json',
    'v5/BLIND/survival/readings.json',
    'v5/BLIND/survival/repeat.py',
    'v5/BLIND/survival/ring.md',
    'v5/BLIND/survival/s651.py',
    'v5/BLIND/survival/s652.py',
    'v5/BLIND/survival/s653.py',
    'v5/BLIND/survival/s654.py',
    'v5/BLIND/survival/s655.py',
    'v5/BLIND/survival/s656.py',
    'v5/BLIND/survival/s657.py',
    'v5/BLIND/survival/s658.py',
    'v5/BLIND/survival/s659.py',
    'v5/BLIND/survival/s660.py',
    'v5/BLIND/survival/s661.py',
    'v5/BLIND/survival/s662.py',
    'v5/BLIND/survival/s663.py',
    'v5/BLIND/survival/s664.py',
    'v5/BLIND/survival/s665.py',
    'v5/BLIND/survival/s666.py',
    'v5/BLIND/survival/s667.py',
    'v5/BLIND/survival/s668.py',
    'v5/BLIND/survival/s669.py',
    'v5/BLIND/survival/s670.py',
    'v5/BLIND/survival/s671.py',
    'v5/BLIND/survival/s672.py',
    'v5/BLIND/survival/s673.py',
    'v5/BLIND/survival/s674.py',
    'v5/BLIND/survival/s675.py',
    'v5/BLIND/survival/s676.py',
    'v5/BLIND/survival/s677.py',
    'v5/BLIND/survival/s678.py',
    'v5/BLIND/survival/s679.py',
    'v5/BLIND/survival/s680.py',
    'v5/BLIND/survival/s681.py',
    'v5/BLIND/survival/s682.py',
    'v5/BLIND/survival/s683.py',
    'v5/BLIND/survival/s684.py',
    'v5/BLIND/survival/s685.py',
    'v5/BLIND/survival/s686.py',
    'v5/BLIND/survival/s687.py',
    'v5/BLIND/survival/s688.py',
    'v5/BLIND/survival/s689.py',
    'v5/BLIND/survival/s690.py',
    'v5/BLIND/survival/s691.py',
    'v5/BLIND/survival/s692.py',
    'v5/BLIND/survival/s693.py',
    'v5/BLIND/survival/s694.py',
    'v5/BLIND/survival/s695.py',
    'v5/BLIND/survival/s696.py',
    'v5/BLIND/survival/s697.py',
    'v5/BLIND/survival/s698.py',
    'v5/BLIND/survival/s699.py',
    'v5/BLIND/survival/s700.py',
    'v5/BLIND/survival/s701.py',
    'v5/BLIND/survival/s702.py',
    'v5/BLIND/survival/s703.py',
    'v5/BLIND/survival/s704.py',
    'v5/BLIND/survival/s705.py',
    'v5/BLIND/survival/s706.py',
    'v5/BLIND/survival/s707.py',
    'v5/BLIND/survival/s708.py',
    'v5/BLIND/survival/s709.py',
    'v5/BLIND/survival/s710.py',
    'v5/BLIND/survival/s711.py',
    'v5/BLIND/survival/s712.py',
    'v5/BLIND/survival/s713.py',
    'v5/BLIND/survival/s714.py',
    'v5/BLIND/survival/s715.py',
    'v5/BLIND/survival/s716.py',
    'v5/BLIND/survival/s717.py',
    'v5/BLIND/survival/s718.py',
    'v5/BLIND/survival/s719.py',
    'v5/BLIND/survival/s720.py',
    'v5/BLIND/survival/s721.py',
    'v5/BLIND/survival/s722.py',
    'v5/BLIND/survival/s723.py',
    'v5/BLIND/survival/s724.py',
    'v5/BLIND/survival/tracks.json',
    'v5/BLIND/survival/windows.json',
    'v5/BLIND/survival/windows.md',
    'v5/BLIND/survival/windows.py',
    'v5/BLIND/transport.py',
    'v5/BLIND/verify_all.py',
    'v5/CELL.html',
    'v5/CHECKING.md',
    'v5/COMPARISONS.md',
    'v5/CREDITS.md',
    'v5/FROM_FIRST_PRINCIPLES.html',
    'v5/HISTORY.md',
    'v5/JOINT.md',
    'v5/LICENSE',
    'v5/OPEN_PROBLEMS.md',
    'v5/PASSPORT.md',
    'v5/QUESTIONS.md',
    'v5/README.md',
    'v5/RELEASE_NOTES.md',
    'v5/RINGS.md',
    'v5/SHA256SUMS',
    'v5/benchmarks.json',
    'v5/boundaries.json',
    'v5/check_programme.py',
    'v5/docs/BLIND_00_DETERMINANTAL_S2_MODEL.md',
    'v5/docs/BLIND_00_DETERMINANTAL_S2_MODEL_FIG1.png',
    'v5/docs/BLIND_01_PROTON.md',
    'v5/docs/BLIND_01_PROTON_FIG1.png',
    'v5/docs/BLIND_02_NEUTRINO.md',
    'v5/docs/BLIND_02_NEUTRINO_FIG1.png',
    'v5/docs/BLIND_03_NUCLEAR_BINDING.md',
    'v5/docs/BLIND_03_NUCLEAR_BINDING_FIG1.png',
    'v5/docs/BLIND_04_LIGHT_AND_CHARGE.md',
    'v5/docs/BLIND_04_LIGHT_AND_CHARGE_FIG1.png',
    'v5/docs/BLIND_05_SPIN_AND_QUANTUM_PHASE.md',
    'v5/docs/BLIND_05_SPIN_AND_QUANTUM_PHASE_FIG1.png',
    'v5/docs/BLIND_06_GRAVITY_AND_OPTICAL_GEOMETRY.md',
    'v5/docs/BLIND_06_GRAVITY_AND_OPTICAL_GEOMETRY_FIG1.png',
    'v5/docs/BLIND_07_LATE_COSMOLOGY.md',
    'v5/docs/BLIND_07_LATE_COSMOLOGY_FIG1.png',
    'v5/docs/BLIND_08_ELECTRON.md',
    'v5/docs/BLIND_08_ELECTRON_FIG1.png',
    'v5/docs/BLIND_09_UNIQUE_L_ALPHA_STRUCTURAL_LAWS.md',
    'v5/docs/protocols/LAB_01_NBN_THZ_HIGGS.md',
    'v5/docs/protocols/LAB_02_NBTIN_BI_JTWPA.md',
    'v5/docs/protocols/LAB_03_QET_PURCELL_STASIS.md',
    'v5/docs/protocols/LAB_04_FEGE_3D_HOPFIONS.md',
    'v5/docs/protocols/LAB_05_COMOVING_AFM_AND_CUMULANT_JUMP.md',
    'v5/docs/protocols/README.md',
    'v5/joint.json',
    'v5/legacy-review.json',
    'v5/map.json',
    'v5/programme.json',
    'v5/reader.html',
    'v5/routes.json',
    'v5/sources.json',
    'v5/tables/radius-fit.json',
    'v5/verify_all.py',
    'v5/versions.json',

    ".github/workflows/verify.yml", ".gitignore", "AGENTS.md", "archive/v4/BLIND_AUTONOMY_AUDIT_v4_0.md",
    "CITATION.cff", "CONTRIBUTING.md", "CREDITS.md",
    "LICENSE", "README.md", "archive/v4/V4_0_RELEASE_READINESS_FOR_AUDIT.md", "llms.txt", "verify_all.py",
    HERO, *FIGURES, *PREDICTION_FILES, *PROTOCOL_FILES, *STANDARD_FILES,
    *(f"docs/{name}" for name in EXPECTED_DOCS),
    *(f"data/{name}" for name in DATA_FILES),
)

GITHUB_URL = "https://github.com/zalivar71/determinantal-s2-sigma-model"
ZENODO_ORCID_URL = "https://zenodo.org/search?q=creators.orcid:0009-0006-5973-0085&sort=newest"

EMAIL_RE = re.compile(r"[A-Za-z0-9._%+\-]+@[A-Za-z0-9.\-]+\.[A-Za-z]{2,}")


def private_word(text):
    return next((s for s in re.findall(r"\b\w{5}\b", text.lower()) if hashlib.sha256(s.encode()).hexdigest() == '3608e4bd0e693177369e17f48cdf750eb962b86aaac1bf6b50c7a46d52f7d94b'), None)


def private_reference(text):
    forbidden = ('ee3aa5671facce0ff59d1ed4d1d4225ed7598bd05379cb00d95e1e8526958f7a', '642fa6c347190ac9401dea6f0d3805b25e503a20e8d37b5513e427d1413118a8', '9d02bfd91a3097647854436e80aa19db33a37ecb9c96701c1de6d1a6b6613f97', '8e17a5991961ae70d10b4bc4cd2d39dcf02ba8da482de6013f3555fa1fb6d375', '938c466c780edd4ec8c175c14a158188e767ee03218696e721081482dfaddd6d', '85ebbfe84261e902a92ef5d98b2814a67c655ebffa0bccc20ca6f48a2a375ca1')
    return any(hashlib.sha256(s.encode()).hexdigest() in forbidden for s in re.findall(r"(?=([0-9a-f]{9}))",text.lower()))


def require(condition, message):
    if not condition:
        raise RuntimeError(f"VERIFICATION FAILED: {message}")


def require_close(actual, expected, tol, label):
    if not (math.isfinite(actual) and math.isfinite(expected)):
        raise RuntimeError(f"VERIFICATION FAILED ({label}): non-finite value {actual} vs {expected}")
    diff = abs(actual - expected)
    if diff > tol:
        raise RuntimeError(
            f"VERIFICATION FAILED ({label}): actual={actual!r}, expected={expected!r}, "
            f"|diff|={diff:.3e} > tol={tol:.3e}"
        )


def cgamma(z):
    """Complex Gamma function via 9-term Lanczos approximation (g=7, ~15 digits)."""
    coeffs = (
        0.99999999999980993,
        676.5203681218851,
        -1259.1392167224028,
        771.32342877765313,
        -176.61502916214059,
        12.507343278686905,
        -0.13857109526572012,
        9.9843695780195716e-6,
        1.5056327351493116e-7,
    )
    z = complex(z)
    if z.real < 0.5:
        return cmath.pi / (cmath.sin(cmath.pi * z) * cgamma(1.0 - z))
    z -= 1.0
    x = complex(coeffs[0], 0.0)
    for idx in range(1, len(coeffs)):
        x += coeffs[idx] / (z + idx)
    t = z + 7.5
    return cmath.sqrt(2.0 * cmath.pi) * (t ** (z + 0.5)) * cmath.exp(-t) * x


def exact_sheet_impedance_alpha0(a, k_ell):
    """Exact pure-root pi-sheet central impedance Z_imp = q^2 * Gamma(z)Gamma(w) / [2 Gamma(z+1/2)Gamma(w+1/2)]."""
    s = math.sqrt(1.0 - a * a)
    q = k_ell / s
    mu = math.sqrt(1.0 + k_ell * k_ell)
    disc = 1.0 - 4.0 * (a * q) ** 2
    lam = (-1.0 + cmath.sqrt(disc)) / 2.0
    z = (mu - lam) / 2.0
    w = (1.0 + mu + lam) / 2.0
    val = (q * q) * (cgamma(z) * cgamma(w)) / (2.0 * cgamma(z + 0.5) * cgamma(w + 0.5))
    require(abs(val.imag) < 1e-12, f"Z_imp imaginary part too large: {val.imag}")
    return val.real


def hyp2f1(a, b, c, z, max_terms=400):
    """Convergent Gauss hypergeometric series 2F1(a, b; c; z) for |z| < 1."""
    require(abs(z) < 1.0, f"hyp2f1 requires |z| < 1, got {z}")
    total = 1.0
    term = 1.0
    for k in range(max_terms):
        term *= ((a + k) * (b + k)) / ((c + k) * (k + 1)) * z
        total += term
        if abs(term) < 1e-16 * max(1.0, abs(total)):
            break
    return total


def exact_future_cone_phase_lead(alpha, panels=4000):
    """Exact alpha-only comoving phase lead Delta_chi_inf(alpha) via composite Simpson rule."""
    if alpha == 0.0:
        return 0.0
    require(panels % 2 == 0 and panels >= 100, "panels must be even >= 100")

    def integrand(x):
        g = math.sqrt((1.0 + 2.0 * alpha * (x ** 3)) / (1.0 + 2.0 * alpha * x))
        # Note: c_psi/c_z = 1/g, and (c_psi - c_z)/(3 s (1-s^2)) simplifies to the exact integral:
        # Delta_chi_inf = (2*alpha/3) * int_0^1 x*g_inv / ((1+2*alpha*x)*(1+g_inv)) dx
        # Check algebraic identity: g_inv = sqrt((1+2*alpha*x)/(1+2*alpha*x^3)) = 1/g,
        # g_inv/(1+g_inv) = 1/(1+g). Wait: let us evaluate with g_ratio = sqrt((1+2*a*x)/(1+2*a*x^3)) vs inverse.
        return (x * g) / ((1.0 + 2.0 * alpha * x) * (1.0 + g))

    h = 1.0 / panels
    acc = integrand(0.0) + integrand(1.0)
    for i in range(1, panels):
        w = 4.0 if (i % 2 == 1) else 2.0
        acc += w * integrand(i * h)
    return (2.0 * alpha / 3.0) * (h / 3.0) * acc


def audit_zero_asserts(script_path):
    """Verify via Python AST that verify_all.py contains zero ast.Assert nodes."""
    tree = ast.parse(script_path.read_text(encoding="utf-8"), filename=str(script_path))
    asserts = [node for node in ast.walk(tree) if isinstance(node, ast.Assert)]
    require(len(asserts) == 0, f"{script_path.name} contains {len(asserts)} ast.Assert statement(s)")


def verify_sheet_dataset(data_dir):
    data = json.loads((data_dir / "sheet_crossover_and_impedance.json").read_text(encoding="utf-8"))

    # 1. Pure-root Legendre/Gamma impedance vs Riccati ODE and FD grids
    impedance_rows = data["exact_impedance_alpha0"]
    expected_grid = [(a, k_ell) for a in (0.4, 0.8) for k_ell in (0.3, 1.0, 3.0)]
    require(
        [(row["a"], row["k_ell"]) for row in impedance_rows] == expected_grid,
        "impedance grid is incomplete or changed",
    )
    for row in impedance_rows:
        z_exact = exact_sheet_impedance_alpha0(row["a"], row["k_ell"])
        require_close(row["gamma"], z_exact, 1e-12, f"Z_imp gamma a={row['a']} kell={row['k_ell']}")
        require_close(row["riccati"], z_exact, 1e-11, f"Z_imp riccati a={row['a']} kell={row['k_ell']}")
        fd = row["fd_grids"]
        require(
            abs(fd[2] - z_exact) < abs(fd[1] - z_exact) < abs(fd[0] - z_exact),
            f"FD impedance must converge monotonically for a={row['a']} kell={row['k_ell']}",
        )

    # 2. Crossover profiles (exact alpha=0 formulas: sigma=2a, R_cross=1/a, C_far=1/(2*pi*sigma), C_short=1/(4*pi*a^2))
    for prof in data["crossover_profiles"]:
        a = prof["a"]
        if prof["alpha"] == 0.0:
            require_close(prof["sigma"], 2.0 * a, 1e-12, f"sigma(alpha=0, a={a})")
            require_close(prof["R_cross"], 1.0 / a, 1e-12, f"R_cross(alpha=0, a={a})")
            require_close(prof["C_far"], 1.0 / (4.0 * math.pi * a), 1e-12, f"C_far(alpha=0, a={a})")
            require_close(prof["C_short"], 1.0 / (4.0 * math.pi * a * a), 1e-12, f"C_short(alpha=0, a={a})")
        require_close(
            prof["R_cross"], prof["C_short"] / prof["C_far"], 1e-10, f"R_cross = C_short/C_far a={a}"
        )

    # 3. Strict monotonicity of R|F_R| toward 1/(2*pi*sigma)
    mono = data["rforce_monotonicity_a04_alpha0"]
    rf = mono["R_abs_F"]
    for i in range(len(rf) - 1):
        require(rf[i] > rf[i + 1], f"R|F_R| must decrease strictly at index {i}")
    far_exact = 1.0 / (4.0 * math.pi * mono["a"])
    require_close(mono["exact_far_limit_1_over_2pi_sigma"], far_exact, 1e-12, "exact far limit")
    require_close(rf[-1], far_exact, 1e-6, "R|F_R| at R/ell=12 approaches far limit")

    # 4. Exact transverse instability band edge k_* = a*sqrt(1-a^2)
    for row in data["transverse_band_edge_alpha0"]:
        a = row["a"]
        k_star_exact = a * math.sqrt(1.0 - a * a)
        ell_exact = math.sqrt(1.0 - a * a) / a
        require_close(row["k_star_measured"], k_star_exact, 5e-5, f"k_* a={a}")
        require_close(row["ell"], ell_exact, 1e-12, f"ell a={a}")

    # 5. SPARC zero-fit benchmark
    sparc = data["sparc_zero_fit_no_vflat"]
    require(sparc["galaxies"] == 44 and sparc["outer_points"] == 309, "SPARC sample size mismatch")
    s = sparc["summary"]
    require_close(s["R_eff"]["median_absolute_dex"], 0.10210067581, 1e-9, "SPARC R_eff median dex")
    require_close(s["baryons"]["median_absolute_dex"], 0.32449238099, 1e-9, "SPARC baryons median dex")
    require(s["R_eff"]["median_absolute_dex"] < s["R_disk"]["median_absolute_dex"] < s["R_HI"]["median_absolute_dex"] < s["baryons"]["median_absolute_dex"], "SPARC ordering mismatch")

    # 6. fa32127d1 blind 5-fold CV SPARC benchmark & cold patch secants
    cv = data["sparc_blind_5fold_cv_fa32127d1"]
    require(cv["sealed_commit"] == "fa32127d1" and cv["per_galaxy_parameters"] == 0 and cv["vflat_excluded"], "fa32127d1 SPARC metadata mismatch")
    secants = cv["cold_patch_neutrality_secants"]
    require(len(secants) == 3 and abs(secants[2] - 1.0 / 3.0) < abs(secants[1] - 1.0 / 3.0) < abs(secants[0] - 1.0 / 3.0), "cold patch secants must converge to 1/3")
    require_close(secants[2], 1.0 / 3.0, 5e-5, "finest cold patch secant vs 1/3")
    for cid, expected_pts in (("123", 1146), ("153", 1283)):
        c = cv["cohorts"][cid]
        require(c["outer_points"] == expected_pts, f"SPARC {cid} outer_points mismatch")
        for mode in ("local", "total"):
            m = c[mode]
            require(m["M_bar_sqrt"] < m["M_bar_cube_root"] < m["R_eff"] < c["baryons_median_abs_dex"], f"SPARC {cid} {mode} ordering mismatch")
    # Exported medians from sealed fa32127d1, for the four headline square-root comparisons.
    for cid, local, total in (
        ("123", 0.044850297219, 0.040765810802),
        ("153", 0.048446123217, 0.046155242805),
    ):
        for mode, expected in (("local", local), ("total", total)):
            actual = cv["cohorts"][cid][mode]["M_bar_sqrt"]
            require_close(actual, expected, 5e-12, f"SPARC {cid} {mode} sqrt median")
    require(cv["cohorts"]["123"]["local"]["sqrt_beats_cube_root_galaxies"] == 86, "SPARC 123 local win count mismatch")
    require(cv["cohorts"]["153"]["local"]["sqrt_beats_cube_root_galaxies"] == 103, "SPARC 153 local win count mismatch")

    # 7. fa32127d1 constant-Q free-patch edge slip & charge-force reciprocity
    slip = data["constant_Q_patch_edge_slip_fa32127d1"]
    require(slip["min_D"] > 0.8, "constant-Q edge slip min_D <= 0.8")
    for row in slip["rows"]:
        require(row["lambda_times_ell2"] < -1.2, f"expected strictly negative edge slip eigenvalue at R/ell={row['R_over_ell']}")
        require(row["reciprocity_relative_error"] < 1e-7, f"charge-force reciprocity error too large at R/ell={row['R_over_ell']}")


def verify_one_eighteenth_dataset(data_dir):
    data = json.loads((data_dir / "stored_momentum_and_one_eighteenth.json").read_text(encoding="utf-8"))

    # 1. Stored momentum cancellation: 1/3 <= C_mech/C_stat <= 2/3 and exact cancellation identity
    sm = data["stored_momentum_alpha001_mesh51"]
    for row in sm["rows"]:
        c_stat = row["canonical_static"]
        c_mech = row["mechanical_initial"]
        corr = row["storage_correction"]
        frac = row["fraction_cancelled"]
        require_close(c_stat + corr, c_mech, 1e-9, f"stored momentum balance H={row['H']} {row['branch']}")
        require_close(-corr / c_stat, frac, 1e-9, f"fraction cancelled H={row['H']} {row['branch']}")
        ratio = c_mech / c_stat
        require((1.0 / 3.0) - 1e-6 <= ratio <= (2.0 / 3.0) + 1e-6, f"rank<=2 bound violated: {ratio}")
        require(0.63 <= frac <= 0.67, f"cancelled fraction out of 63.8%-66.4% band: {frac}")

    # 2. Derrick static virial ceiling 2*(1+2*alpha)/27
    dv = data["derrick_virial_ceiling_alpha001"]
    alpha = dv["alpha"]
    ceiling_exact = 2.0 * (1.0 + 2.0 * alpha) / 27.0
    require_close(dv["stationary_ceiling"], ceiling_exact, 1e-11, "Derrick static ceiling")
    require_close(dv["light_bending_chi_slow"], 2.0 / 3.0, 1e-12, "chi_slow")
    require_close(dv["light_bending_chi_fast"], 2.0 / (3.0 * (1.0 + 2.0 * alpha)), 1e-12, "chi_fast")
    for core in dv["cores"]:
        require(0.0 < core["isotropic_C_s"] <= ceiling_exact, f"C_s exceeds Derrick ceiling for H={core['H']}")
        require_close(core["isotropic_C_s"], core["virial_estimate_of_C"], 1e-12, f"virial identity H={core['H']}")

    # 3. 1/18 limit convergence as alpha -> 0
    conv = data["one_eighteenth_convergence_n192"]
    exact_limit = 1.0 / 18.0
    require_close(conv["exact_slow_limit"], exact_limit, 1e-15, "exact 1/18 limit")
    rows = conv["rows"]
    for i in range(len(rows) - 1):
        require(rows[i]["alpha"] > rows[i + 1]["alpha"], "alphas must decrease")
        require(
            abs(rows[i + 1]["C_s_H1"] - exact_limit) < abs(rows[i]["C_s_H1"] - exact_limit),
            "C_s(H=1) must converge monotonically to 1/18",
        )
        require(
            abs(rows[i + 1]["C_s_H2"] - exact_limit) < abs(rows[i]["C_s_H2"] - exact_limit),
            "C_s(H=2) must converge monotonically to 1/18",
        )
        require(rows[i + 1]["C_f_H1"] < rows[i]["C_f_H1"], "C_f(H=1) must decrease toward 0")
        require(rows[i + 1]["C_f_H2"] < rows[i]["C_f_H2"], "C_f(H=2) must decrease toward 0")
    require_close(rows[-1]["C_s_H1"], exact_limit, 1e-6, "C_s(H=1) at alpha=1e-7 vs 1/18")
    require_close(rows[-1]["C_s_H2"], exact_limit, 1e-6, "C_s(H=2) at alpha=1e-7 vs 1/18")

    # 4. fa32127d1 a > 0 GL(3) tensor virial & 3D non-axisymmetric FE ratios
    gl3 = data["corotating_gl3_tensor_virial_fa32127d1"]
    a = gl3["a"]
    alpha = gl3["alpha"]
    s = math.sqrt(1.0 - a * a)
    upper_exact = (1.0 + 2.0 * alpha) / (6.0 * s)
    target_exact = (1.0 + 2.0 * alpha) * s / (3.0 * (1.0 + 2.0 * alpha * s))
    require(2.0 * s * s > 1.0 + 2.0 * alpha * s, "GL(3) exclusion inequality 2*s^2 > 1 + 2*alpha*s must hold")
    require_close(gl3["exact_upper_bound"], upper_exact, 1e-12, "GL(3) upper bound (1+2*alpha)/(6*s)")
    require_close(gl3["short_wave_latitudinal_target"], target_exact, 1e-10, "short-wave latitudinal target C_2x")
    require(upper_exact < target_exact, "GL(3) upper bound must lie strictly below optical target C_2x")
    require(gl3["min_D"] > 0.8, "GL(3) FE min_D <= 0.8")
    for fe in gl3["fe_3d_nonaxisymmetric_fine"]:
        require(0.0 < fe["C_mech"] < upper_exact, f"FE C_mech exceeds GL(3) bound for H={fe['H']}")
        ratio_exact = (2.0 * target_exact) / fe["C_mech"]
        require_close(fe["light_to_body_ratio"], ratio_exact, 1e-6, f"FE light-to-body ratio H={fe['H']}")
        require(fe["identity_absolute_error"] < 1e-12, f"GL(3) virial identity error too large for H={fe['H']}")


def verify_milne_dataset(data_dir):
    data = json.loads((data_dir / "milne_memory_and_crossing_shift.json").read_text(encoding="utf-8"))

    # 1. Primary tau^-4 hypergeometric factor 2F1(-2/3, 1/3; 2; e^-6X)
    p4 = data["primary_tau_minus_4"]
    X0 = math.asinh((p4["tau0"] ** 3) / p4["C_alpha0"]) / 3.0
    zeta0 = math.exp(-6.0 * X0)
    Y3_exact = ((1.0 - zeta0) ** (-2.0 / 3.0)) * hyp2f1(-2.0 / 3.0, 1.0 / 3.0, 2.0, zeta0)
    require_close(p4["alpha0_exact_Y3_factor"], Y3_exact, 1e-13, "Y3 hypergeometric factor")

    # Verify alpha=0.01 convergence 1.69409 vs 1.69406
    a01_uncomp = [r for r in p4["benchmarks"] if r["alpha"] == 0.01 and not r["compensated"]]
    require(len(a01_uncomp) == 3, "expected 3 grid resolutions for alpha=0.01 primary memory")
    errs = [abs(r["pde_scaled_eta6"] - r["theory_kernel"]) for r in a01_uncomp]
    require(errs[2] < errs[1] < errs[0], "primary tau^-4 PDE must converge across grids 64->128->256")
    require(errs[2] < 5e-5, f"finest primary tau^-4 error too large: {errs[2]}")

    # 2. Compensated K3=0 secondary tau^-7 via 2F1(-2/3, 4/3; 3; e^-6X) & positive prefactor
    s7 = data["secondary_tau_minus_7_and_nonlinear_return"]
    lin = s7["compensated_linear_alpha0"]
    Y6_exact = ((1.0 - zeta0) ** (-2.0 / 3.0)) * hyp2f1(-2.0 / 3.0, 4.0 / 3.0, 3.0, zeta0)
    require_close(lin["Y6_exact"], Y6_exact, 1e-13, "Y6 hypergeometric factor")
    require_close(lin["Y6_ode"], Y6_exact, 1e-11, "Y6 ODE vs hypergeometric")
    # Positive prefactor 80*(27d+1)*c1^2 / [9*(1+d)^2] > 0 for all d = 2*alpha >= 0
    for d in (0.0, 0.02, 1.0):
        pref = 80.0 * (27.0 * d + 1.0) / (9.0 * ((1.0 + d) ** 2))
        require(pref > 0.0, f"secondary memory prefactor must be > 0 for d={d}")
    require_close(lin["pde_scaled_n128_eta45"], lin["predicted_scaled"], 1e-3, "tau^-7 PDE vs theory")
    require_close(lin["characteristic_113bit_n128_eta50"], lin["predicted_scaled"], 2e-3, "tau^-7 113-bit vs theory")

    # Nonlinear even eps^2*tau^-4 return (1.319 / 1.287)
    for row in s7["nonlinear_even_eps2_tau_minus_4"]:
        require(row["D_min"] > 0.5, f"nonlinear Milne memory D_min too small: {row['D_min']}")
        require_close(
            row["nonlinear_plateau_eta6"],
            row["second_order_current_eta6"],
            2e-4,
            f"nonlinear vs 2nd-order current alpha={row['alpha']}",
        )

    # 3. Barbashov-Chernikov crossing delay Delta_t = F/(1-a^2)
    bc = data["barbashov_chernikov_crossing_delay_alpha0"]
    runs = bc["runs"]
    require([run["a"] for run in runs] == [0.0, 0.35, 0.75], "crossing delay grid is incomplete")
    # The archive uses p(u)=A(1-(u/L)^2)^6 for |u|<L, L=3/2.
    # In these profile coordinates ∫p'² du = 64 A² L B(3/2,11).
    # F_left in the physical characteristic coordinate is s times this integral.
    beta = math.gamma(1.5) * math.gamma(11) / math.gamma(12.5)
    integral = 64 * bc["amplitude_A"] ** 2 * 1.5 * beta
    for run in runs:
        delay = integral / math.sqrt(1 - run["a"] ** 2)
        require_close(run["exact_delay"], delay, 5e-12, f"crossing delay from profile a={run['a']}")
        require(run["min_D_sampled"] > 0.0, f"Barbashov-Chernikov min_D <= 0 at a={run['a']}")
        rel_err = abs(run["measured_delay"] - run["exact_delay"]) / run["exact_delay"]
        require(rel_err < 2e-5, f"Barbashov-Chernikov relative delay error {rel_err} at a={run['a']}")
        require_close(run["right_P_after_over_incoming"], 1.0, 1e-6, f"elastic momentum conservation a={run['a']}")


def verify_trapped_cones_dataset(data_dir):
    data = json.loads((data_dir / "trapped_cones_and_sech_layers.json").read_text(encoding="utf-8"))

    # 1. Sharp inward flux lower bound c_* = (1 - |a|)/(1 + 2*alpha)
    fl = data["sharp_flux_lower_bound"]
    for sample in fl["samples"]:
        c_exact = (1.0 - abs(sample["a"])) / (1.0 + 2.0 * sample["alpha"])
        require_close(sample["c_star"], c_exact, 1e-14, f"c_* a={sample['a']} alpha={sample['alpha']}")
    reg = fl["trapped_pulse_regularity_check"]
    require(reg["alpha0_min_D"] > 0.0 and reg["alpha01_min_D"] > 0.0, "trapped pulse D_min must stay > 0")

    # 2. Future-cone alpha-only comoving phase lead Delta_chi_inf(alpha)
    dchi_by_alpha = {}
    phase_by_alpha_c = {}
    for row in data["future_cone_phase_lead"]:
        alpha = row["alpha"]
        expected = exact_future_cone_phase_lead(alpha)
        require_close(row["dchi"], expected, 1e-11, f"Delta_chi_inf(alpha={alpha})")
        require_close(row["direct_dchi"], expected, 1e-11, f"direct Delta_chi_inf(alpha={alpha})")
        if alpha in dchi_by_alpha:
            require_close(row["dchi"], dchi_by_alpha[alpha], 1e-14, f"C-independence at alpha={alpha}")
        dchi_by_alpha[alpha] = row["dchi"]
        phase_by_alpha_c[(alpha, row["C"])] = row["phase"]

    # Check exact sgn(C)|C|^{1/3} scaling between C=1 and C=-8 at alpha=0.5
    require_close(phase_by_alpha_c[(0.5, -8.0)], -2.0 * phase_by_alpha_c[(0.5, 1.0)], 1e-12, "phase C^{1/3} scaling")
    require_close(dchi_by_alpha[0.5], 0.048675657056427436, 1e-12, "Delta_chi_inf(1/2)")

    # 3. Crossed-wave quadratic source null p0^2 = 1 + (2*alpha*s^3)^-1
    cw = data["crossed_wave_quadratic_null"]
    s = math.sqrt(1.0 - cw["a"] ** 2)
    p0_exact = math.sqrt(1.0 + 1.0 / (2.0 * cw["alpha"] * (s ** 3)))
    require_close(cw["p0"], p0_exact, 1e-13, "crossed-wave null p0")
    require_close(cw["shift"], -cw["fourth"] / cw["quadratic_slope"], 1e-12, "fourth-order null shift")
    for row in cw["rows"]:
        require(row["minimum_D"] > 0.8, f"crossed-wave min_D too small: {row['minimum_D']}")

    # 4. Exact alpha=0 traveling sech phase-jump layer stress-energy vanishing
    sl = data["traveling_sech_phase_jump_layer"]
    a = sl["a"]
    v = sl["v"]
    for row in sl["rows"]:
        require(row["min_D"] > 0.8, f"sech layer min_D <= 0.8 at alpha={row['alpha']}")
        if row["alpha"] == 0.0:
            require(abs(row["delta_E"]) < 1e-14, f"alpha=0 delta_E must vanish: {row['delta_E']}")
            require(abs(row["delta_P"]) < 1e-14, f"alpha=0 delta_P must vanish: {row['delta_P']}")
            require(abs(row["delta_Txx"]) < 1e-14, f"alpha=0 delta_Txx must vanish: {row['delta_Txx']}")
            require_close(row["W"], -a * row["Q"], 1e-12, "alpha=0 W = -a*Q")
        else:
            require_close(row["delta_P"], v * row["delta_E"], 1e-10, f"delta_P = v*delta_E alpha={row['alpha']}")
            require_close(row["delta_Txx"], (v ** 2) * row["delta_E"], 1e-10, f"delta_Txx = v^2*delta_E alpha={row['alpha']}")


def simpson_integrate(func, a, b, panels=4000):
    require(panels % 2 == 0 and panels >= 100, "simpson_integrate requires even panels >= 100")
    h = (b - a) / panels
    acc = func(a) + func(b)
    for idx in range(1, panels):
        w = 4.0 if (idx % 2 == 1) else 2.0
        acc += w * func(a + idx * h)
    return (h / 3.0) * acc


def exact_sargent_fermi(xi):
    require(xi > 1.0, f"Sargent-Fermi endpoint must exceed 1, got {xi}")
    sq = math.sqrt(xi * xi - 1.0)
    return sq * (2.0 * (xi ** 4) - 9.0 * (xi ** 2) - 8.0) / 60.0 + 0.25 * xi * math.log(xi + sq)


def verify_unified_v3_dataset(data_dir):
    data = json.loads((data_dir / "unified_branch_pregeometry_and_solitons_v3.json").read_text(encoding="utf-8"))
    require(data["version"] == "3.0.0", "unified v3 dataset version mismatch")

    c = data["constants"]
    alpha = c["alpha"]
    alpha_em_inv = c["alpha_em_inv"]
    alpha_em = 1.0 / alpha_em_inv
    hbar_dimless = 16.0 * math.pi / alpha_em_inv
    require_close(alpha, 0.003095, 1e-15, "v3 unified alpha")
    require_close(c["hbar_dimless"], hbar_dimless, 1e-15, "v3 hbar_dimless = 16*pi/alpha_EM^-1")

    # 1. Pre-geometric (epsilon_eta = 0 vs epsilon_eta = 1) saddle, Schur-complement, and alpha_G identities
    pg = data["pregeometric_emergent_metric"]
    e1 = pg["epsilon_eta_1_explicit_minkowski"]
    x_max = e1["x_max"]
    require(x_max > 1.0, "eps_eta=1 turning point x_max must exceed 1")
    bd_turn = 1.0 + 6.0 * alpha * (x_max ** 2) - 4.0 * alpha * (x_max ** 3)
    require_close(bd_turn, 0.0, 1e-13, "eps_eta=1 turning-point polynomial 1 + 6*a*x^2 - 4*a*x^3 = 0")
    sig2_max = (x_max + 2.0 * alpha * (x_max ** 3)) / (1.0 + 2.0 * alpha)
    rho_max = (1.0 + 2.0 * alpha) * (x_max - 1.0) / (x_max + 2.0 * alpha * (x_max ** 3))
    require_close(e1["sigma2_max"], sig2_max, 1e-13, "eps_eta=1 sigma2_max")
    require_close(e1["rho_max"], rho_max, 1e-13, "eps_eta=1 rho_max")

    st = e1["stable_branch_rho_0p25"]
    xs = st["x_star"]
    require(1.0 < xs < x_max, "eps_eta=1 stable x_star must lie in (1, x_max)")
    sig2_s = (xs + 2.0 * alpha * (xs ** 3)) / (1.0 + 2.0 * alpha)
    rho_s = (1.0 + 2.0 * alpha) * (xs - 1.0) / (xs + 2.0 * alpha * (xs ** 3))
    require_close(st["sigma2_star"], sig2_s, 1e-13, "eps_eta=1 stable sigma2_star")
    require_close(st["rho_vac"], rho_s, 1e-13, "eps_eta=1 stable rho_vac")
    mg2_s = 2.0 / sig2_s
    bd_num_s = 1.0 + 6.0 * alpha * (xs ** 2) - 4.0 * alpha * (xs ** 3)
    mbd2_s = 2.0 * bd_num_s / (1.0 + 6.0 * alpha * (xs ** 2) + 2.0 * alpha * (xs ** 3))
    require(mg2_s > 0.0 and bd_num_s > 0.0 and mbd2_s > 0.0, "eps_eta=1 stable branch must have nonzero spin-2 & BD poles")
    require_close(st["m_g_phys_sq_MPl1"], mg2_s, 1e-13, "eps_eta=1 nonzero spin-2 gap m_g^2")
    require_close(st["boulware_deser_numerator_1_plus_6ax2_minus_4ax3"], bd_num_s, 1e-13, "eps_eta=1 BD numerator")
    require_close(st["m_BD_coord_sq_MPl1"], mbd2_s, 1e-13, "eps_eta=1 BD pole m_BD^2")

    un = e1["unstable_branch_rho_0p25"]
    xu = un["x_star"]
    require(xu > x_max, "eps_eta=1 unstable x_star must exceed x_max")
    sig2_u = (xu + 2.0 * alpha * (xu ** 3)) / (1.0 + 2.0 * alpha)
    rho_u = (1.0 + 2.0 * alpha) * (xu - 1.0) / (xu + 2.0 * alpha * (xu ** 3))
    require_close(un["sigma2_star"], sig2_u, 1e-11, "eps_eta=1 unstable sigma2_star")
    require_close(un["rho_vac"], rho_u, 1e-13, "eps_eta=1 unstable rho_vac")
    bd_num_u = 1.0 + 6.0 * alpha * (xu ** 2) - 4.0 * alpha * (xu ** 3)
    mbd2_u = 2.0 * bd_num_u / (1.0 + 6.0 * alpha * (xu ** 2) + 2.0 * alpha * (xu ** 3))
    require(bd_num_u < 0.0 and mbd2_u < 0.0 and un["is_tachyonic_BD"], "eps_eta=1 unstable branch must be tachyonic")
    require_close(un["boulware_deser_numerator_1_plus_6ax2_minus_4ax3"], bd_num_u, 1e-11, "eps_eta=1 tachyonic BD numerator")
    require_close(un["m_BD_coord_sq_MPl1"], mbd2_u, 1e-13, "eps_eta=1 tachyonic m_BD^2")

    e0 = pg["epsilon_eta_0_pregeometric_tdiff"]
    tp = e0["tensor_projector_residues_pkg156"]
    require_close(tp["T_traceless_bK_TT"], 1.0 / 12.0, 1e-15, "Pkg156 T_TT bK residue")
    require_close(tp["T_traceless_bK_scalar"], -1.0 / 6.0, 1e-15, "Pkg156 T_s bK residue")
    require_close(tp["T_traceless_bK_scalar"] / tp["T_traceless_bK_TT"], -2.0, 1e-14, "Pkg156 T scalar/TT ratio -2")
    require_close(tp["T_scalar_to_TT_ratio"], -2.0, 1e-15, "Pkg156 recorded T ratio -2")
    require_close(tp["O_full_bK_TT"], 1.0 / 12.0, 1e-15, "Pkg156 O_TT bK residue")
    require_close(tp["O_full_bK_scalar"], 5.0 / 24.0, 1e-15, "Pkg156 O_s bK residue")
    require_close(tp["O_full_bK_scalar"] / tp["O_full_bK_TT"], 2.5, 1e-14, "Pkg156 O scalar/TT ratio 5/2")
    require_close(tp["O_scalar_to_TT_ratio"], 2.5, 1e-15, "Pkg156 recorded O ratio 5/2")
    # Exact 2x2 Schur complement with off-diagonal -sqrt(3)*u: M = [[-X/2 - 3u, -sqrt(3)u], [-sqrt(3)u, -u]]
    for X_val, u_val in ((0.7, 0.25), (3.5, 19.0)):
        m11 = -0.5 * X_val - 3.0 * u_val
        m12 = -math.sqrt(3.0) * u_val
        m22 = -u_val
        det_m = m11 * m22 - m12 * m12
        require_close(det_m, 0.5 * X_val * u_val, 1e-13, "Schur 2x2 determinant X*u/2")
        inv_11 = m22 / det_m
        require_close(inv_11, -2.0 / X_val, 1e-13, "Schur 2x2 (1,1) inverse -2/X independent of u")

    for row in e0["samples"]:
        rho = row["rho_vac"]
        require(0.0 < rho < 1.0 + 2.0 * alpha, f"eps_eta=0 rho_vac out of condensate domain: {rho}")
        x0 = math.sqrt((1.0 + 2.0 * alpha - rho) / (2.0 * alpha * rho))
        sig2_0 = x0 / rho
        sig2_saddle = (x0 + 2.0 * alpha * (x0 ** 3)) / (1.0 + 2.0 * alpha)
        alpha_eff = (1.0 + 2.0 * alpha - rho) / (2.0 * rho)
        require_close(row["x_star"], x0, 1e-12, f"eps_eta=0 x_star rho={rho}")
        require_close(row["sigma2_star"], sig2_0, 1e-11, f"eps_eta=0 sigma2_star rho={rho}")
        require_close(sig2_0, sig2_saddle, 1e-11, f"eps_eta=0 saddle identity rho={rho}")
        require_close(row["alpha_eff"], alpha_eff, 1e-13, f"eps_eta=0 alpha_eff rho={rho}")
        require_close(alpha * (x0 ** 2), alpha_eff, 1e-12, f"eps_eta=0 alpha*x_*^2 == alpha_eff rho={rho}")
        require_close(
            2.0 * alpha_eff / (1.0 + 2.0 * alpha_eff),
            1.0 - rho / (1.0 + 2.0 * alpha),
            1e-14,
            f"eps_eta=0 rescaling identity rho={rho}",
        )
        require(row["m_g_phys_sq"] == 0.0 and row["m_BD_phys_sq"] == 0.0, "eps_eta=0 spin-2 and spin-0 mass gaps must vanish")
        # Transverse contraction: D2*(S:T - (1/3)trS trT) + D0s*((1/3)trS trT) with D0s/D2 = -1/2
        d2 = -4.0 / sig2_0
        d0s = 2.0 / sig2_0
        ratio_res = d0s / d2
        require_close(row["transverse_residue_ratio_D0s_over_D2"], ratio_res, 1e-15, "eps_eta=0 D0s/D2 = -1/2")
        amp_mm = d2 * ((1.0 - 1.0 / 3.0) + ratio_res * (1.0 / 3.0))
        amp_ml = d2 * (1.0 + ratio_res * 0.0)
        gamma_exact = (amp_ml / amp_mm) - 1.0
        require_close(gamma_exact, 1.0, 1e-14, "eps_eta=0 exact PPN gamma = 1")
        require_close(row["A_mass_light_20x20"] / row["A_mass_mass_20x20"], 2.0, 1e-11, "20x20 light/mass ratio = 2")
        require_close(row["gamma_PPN"], 1.0, 1e-11, f"eps_eta=0 20x20 gamma_PPN rho={rho}")

    ag = e0["alpha_G_hierarchy_at_alpha_eff_preserved"]
    w_ref = ag["W_H1_2D_ref"]
    rho_ag = ag["rho_vac_in_M0_units"]
    g2d_exact = w_ref * math.sqrt((1.0 + 2.0 * alpha) / (2.0 * alpha))
    require_close(ag["g_2D_ref"], g2d_exact, 1e-11, "g_2D invariant at alpha=0.003095")
    require_close(ag["canonical_kinetic_coeff"], 0.5, 1e-15, "canonical kinetic coefficient 1/2")
    lam_ratio = ag["required_Lambda_UV_over_M0"]
    alpha_g_calc = (
        6.0 * math.pi * (g2d_exact ** 2) / ((hbar_dimless ** 2) * (lam_ratio ** 2) * rho_ag)
    ) * (1.0 - rho_ag / (1.0 + 2.0 * alpha))
    require_close(alpha_g_calc, c["alpha_G_exp"], 1e-50, "alpha_G exact pre-geometric formula")
    require_close(ag["alpha_G_recomputed"], c["alpha_G_exp"], 1e-50, "recorded alpha_G")
    require_close(ag["S_RG_ln_Lambda_UV_over_M0"], math.log(lam_ratio), 1e-13, "S_RG = ln(Lambda_UV / M_0)")
    mp_cond = ag["monopole_pair_condensate_nzm16"]
    require(mp_cond["n_zm_collective"] == 16, "monopole pair collective zero-mode count n_zm = 16")
    require_close(mp_cond["S_Landau_1loop_4D"], (3.0 * math.pi / 8.0) * alpha_em_inv, 1e-12, "4D 1-loop Landau pole (3*pi/8)*alpha_EM^-1")
    lb_pre = data["helical_electron_ring_and_drift"]["lattice_bianchi_loop_and_clock_window"]
    for cg_pt, seff_rec in (
        (lb_pre["clock_window_c_geom"][0], mp_cond["clock_window_S_eff"][0]),
        (lb_pre["midpoint_c_geom"], mp_cond["clock_midpoint_S_eff"]),
        (lb_pre["clock_window_c_geom"][1], mp_cond["clock_window_S_eff"][1]),
    ):
        sl_pt = cg_pt * alpha_em_inv
        seff_calc = 0.5 * sl_pt - (mp_cond["n_zm_collective"] / 4.0) * math.log(math.sqrt(sl_pt / (2.0 * math.pi)))
        require_close(seff_rec, seff_calc, 1e-12, f"monopole-pair S_eff at c_geom={cg_pt}")
    require(
        mp_cond["clock_window_S_eff"][0] < ag["S_RG_ln_Lambda_UV_over_M0"] < mp_cond["clock_window_S_eff"][1],
        "8A clock window S_eff [49.27, 50.00] must strictly bracket S_RG = 49.49",
    )

    # 2. Helical H = 0 electron vortex ring exact g = 2 identity, 1-loop radiative floor, and clock window
    er = data["helical_electron_ring_and_drift"]
    require(er["frozen_prediction_doi"] == "10.5281/zenodo.24918345", "missing frozen prediction DOI in v3 JSON")
    vp = er["exact_g2_virial_point"]
    require(vp["m_azimuthal"] == 1 and vp["D_min"] > 0.99, "electron ring D_min or m_azimuthal invalid")
    # Pointwise radial cancellation: (dL/dA_phi)/(dL/dA_0) = -m/(omega*rho) => mu_z/q_e = m/(2*omega)
    for rho_probe in (0.35, 1.0, 2.38515583):
        current_ratio = -vp["m_azimuthal"] / (vp["omega"] * rho_probe)
        pointwise_mu_over_q = -0.5 * rho_probe * current_ratio
        require_close(pointwise_mu_over_q, vp["m_azimuthal"] / (2.0 * vp["omega"]), 1e-15, "radial rho cancellation in mu_z")
    require_close(vp["Q_ax"] / hbar_dimless, 0.5, 1e-11, "single-quantum I_ring / hbar = 0.5")
    require_close(vp["I_ring_over_hbar"], 0.5, 1e-11, "recorded I_ring / hbar = 0.5")
    require_close(vp["W_tot"] - vp["omega"] * vp["Q_ax"], -vp["L_tot"], 1e-11, "Legendre identity W - omega*Q = -L")
    require_close((vp["omega"] * vp["Q_ax"]) / vp["W_tot"], 0.5, 1e-11, "virial equipartition eta_vir = 0.5")
    g_recomp = 1.0 + (-vp["L_tot"]) / (vp["omega"] * vp["Q_ax"])
    require_close(g_recomp, 2.0, 1e-11, "exact Dirac g = 1 + (-L)/(omega*Q) = 2")
    require_close(vp["g_exact"], 2.0, 1e-11, "recorded g_exact = 2.0000000")
    require_close(vp["K_tot_MR"], vp["W_tot"] * vp["R_eff"], 1e-13, "K_tot = W_tot * R_eff")
    require_close(vp["K_kin_omQR"], vp["omega"] * vp["Q_ax"] * vp["R_eff"], 1e-13, "K_kin = omega * Q_ax * R_eff")

    rf = er["radiative_1loop_floor"]
    b_cw_std = (2.0 * (alpha_em ** 4)) / (64.0 * (math.pi ** 2))
    b_cw_hbar = hbar_dimless * b_cw_std
    ln_ratio = math.log(8.0 * 193.0 / 1.616e-20)
    require_close(rf["ln_8RC_over_ellPl"], ln_ratio, 1e-13, "ln(8*R_C / ell_Pl)")

    sb = rf["killed_static_bag_baseline"]
    require_close(sb["K_dimless"], 16.0 * (math.pi ** 2), 1e-12, "static bag K = 16*pi^2")
    require_close(sb["v_vol"], (4.0 * math.pi) / 3.0, 1e-14, "static bag sphere volume")
    require_close(sb["B_CW"], b_cw_std, 1e-23, "static bag B_CW")
    m_sb = (4.0 / 3.0) * (sb["K_dimless"] ** 0.75) * ((3.0 * sb["v_vol"] * sb["B_CW"]) ** 0.25)
    mu_sb = rf["W_H1_2D_ref"] / m_sb
    require_close(sb["mu_inf"], mu_sb, 1e-11, "killed static bag mu_inf = 104.68")
    require(mu_sb < c["mu_exp"], "static bag baseline must lie below 1836.15")

    mu_vals = []
    me_vals = []
    require(len(rf["ring_variants"]) == 4, "expected 4 1-loop ring floor variants")
    for var in rf["ring_variants"]:
        kv = var["K_dimless"]
        vv = var["v_vol"]
        bv = var["B_CW"]
        require(abs(bv - b_cw_std) < 1e-23 or abs(bv - b_cw_hbar) < 1e-23, f"unexpected B_CW in {var['label']}")
        r_star = (kv / (3.0 * vv * bv)) ** 0.25
        m_fl = (4.0 / 3.0) * (kv ** 0.75) * ((3.0 * vv * bv) ** 0.25)
        mu_inf = rf["W_H1_2D_ref"] / m_fl
        me_fl = c["m_p_MeV"] / mu_inf
        dk_em = (alpha_em * hbar_dimless / (2.0 * math.pi * kv)) * ln_ratio
        mu_em = mu_inf / ((1.0 + dk_em) ** 0.75)
        me_em = c["m_p_MeV"] / mu_em
        require_close(var["R_star_dimless"], r_star, 1e-10, f"R_star {var['label']}")
        require_close(var["M_floor_dimless"], m_fl, 1e-14, f"M_floor {var['label']}")
        require_close(var["mu_inf"], mu_inf, 1e-9, f"mu_inf {var['label']}")
        require_close(var["m_e_floor_MeV"], me_fl, 1e-13, f"m_e_floor {var['label']}")
        require_close(var["mu_inf_with_EM"], mu_em, 1e-9, f"mu_inf_with_EM {var['label']}")
        require_close(var["m_e_floor_with_EM_MeV"], me_em, 1e-13, f"m_e_floor_with_EM {var['label']}")
        require(mu_inf > c["mu_exp"] and mu_em > c["mu_exp"], f"ring floor must exceed 1836.15 in {var['label']}")
        require(me_fl < c["m_e_MeV"] and me_em < c["m_e_MeV"], f"ring floor mass must lie below m_e in {var['label']}")
        mu_vals.extend((mu_inf, mu_em))
        me_vals.extend((me_fl, me_em))

    require_close(rf["mu_inf_ring_bracket"][0], min(mu_vals), 1e-9, "mu_inf ring lower bracket 5446.84")
    require_close(rf["mu_inf_ring_bracket"][1], max(mu_vals), 1e-9, "mu_inf ring upper bracket 16811.66")
    require_close(rf["m_e_floor_ring_bracket_MeV"][0], min(me_vals), 1e-13, "m_e_floor lower bracket 0.0558 MeV")
    require_close(rf["m_e_floor_ring_bracket_MeV"][1], max(me_vals), 1e-13, "m_e_floor upper bracket 0.1723 MeV")

    lb = er["lattice_bianchi_loop_and_clock_window"]
    c_lo, c_hi = lb["clock_window_c_geom"]
    require(
        lb["c_geom_4x_1slice_lower"] < c_lo < lb["midpoint_c_geom"] < c_hi < lb["c_geom_closed_dipole_loop_upper"],
        "4D lattice Bianchi loop [0.7427, 0.8694] must strictly bracket clock window [0.8027, 0.8136]",
    )
    tau_p_s = c["hbar_MeV_s"] / c["m_p_MeV"]
    mu_cons = rf["ring_variants"][0]["mu_inf_with_EM"]
    fac_1m = 1.0 - ((c["mu_exp"] / mu_cons) ** 4)
    beta_t0 = ((mu_cons / c["mu_exp"]) ** 4) - 1.0
    for cg, expected_rate in (
        (c_lo, lb["clock_window_dmu_over_mu_yr"][1]),
        (lb["midpoint_c_geom"], lb["midpoint_dmu_over_mu_yr"]),
        (c_hi, lb["clock_window_dmu_over_mu_yr"][0]),
    ):
        tau_mem_yr = (tau_p_s / c["sec_per_yr"]) * math.exp(cg * alpha_em_inv)
        rate_yr = (0.25 / tau_mem_yr) * fac_1m
        require(rate_yr > 0.0, "present-epoch drift dot(mu)/mu must be strictly positive")
        require_close(rate_yr, expected_rate, 1e-28, f"clock drift rate at c_geom={cg}")
    tau_mid_yr = (tau_p_s / c["sec_per_yr"]) * math.exp(lb["midpoint_c_geom"] * alpha_em_inv)
    dtau_z25 = c["t0_yr"] - (c["t0_yr"] / 3.5)
    mu_z25 = mu_cons / ((1.0 + beta_t0 * math.exp(dtau_z25 / tau_mid_yr)) ** 0.25)
    dmu_z25 = (mu_z25 - c["mu_exp"]) / c["mu_exp"]
    require_close(lb["midpoint_Delta_mu_over_mu_z2p5"], dmu_z25, 1e-17, "quasar lookback shift at z=2.5")

    # 3. Proton PRad form factor, 3-body Sargent-Fermi neutron lifetime, and 3D polarized deuteron
    pnd = data["proton_neutron_and_3d_deuteron"]
    pr = pnd["proton_H1_and_axial_inertia"]
    require(20.15 < pr["E_H1_polished"] < pr["E_H1_48x34"] < 20.30, "H=1 energy bounds violated")
    require_close(pr["r_p_hopf_slope_fm"], pr["r_p_PRad_exp_fm"], 1e-3, "PRad proton charge radius match")
    require(pr["max_FF_diff_vs_PRad_0p001_0p06_GeV2"] < 0.01, "PRad form-factor max discrepancy >= 1%")
    require(0.16 < pr["I3_axial_dipole_tail"] < 0.17, "finite axial inertia I_3 out of range")
    require_close(
        pr["Delta_E_isorot_15Rp_MeV"] + pr["dm_EM_MeV"],
        pr["dm_np_2D_relaxed_15Rp_MeV"],
        1e-12,
        "2D isorotational + EM neutron-proton splitting balance",
    )
    py1 = pr["one_scale_coulomb_hopf_peierls_yoccoz"]
    r_intr_calc = math.sqrt((py1["r_rms_coulomb_hopf"] ** 2) - (py1["R_CM_coherent"] ** 2))
    xi_py_calc = py1["M_PY_relativistic"] * r_intr_calc / hbar_dimless
    beta_z4_calc = -hbar_dimless / (6.0 * (math.pi ** 2))
    z4_rat_calc = 1.0 + beta_z4_calc * math.log(c["m_p_MeV"] / c["m_e_MeV"])
    xi_z4_calc = xi_py_calc * z4_rat_calc
    rp_z4_calc = pr["r_p_PRad_exp_fm"] * (xi_z4_calc / py1["Xi_p_exp"])
    require_close(py1["Z4_ratio_Mp_over_me"], z4_rat_calc, 1e-12, "1-loop Z4(M_p)/Z4(m_e) ratio")
    require_close(py1["Xi_p_1sc_PY"], xi_py_calc, 1e-12, "1-scale Peierls-Yoccoz Xi_p = 4.4827")
    require_close(py1["Xi_p_1sc_PY_Z4"], xi_z4_calc, 1e-12, "1-scale PY + Z4 Xi_p = 4.2740")
    require_close(py1["R_p_1sc_PY_Z4_fm"], rp_z4_calc, 1e-12, "1-scale PY + Z4 R_p = 0.8989 fm")
    require(py1["max_FF_diff_coulomb_hopf_vs_PRad_pct"] < 0.60, "Coulomb-gauge Hopf PRad form factor < 0.6%")

    hyb = pr["hybrid_waveguide_neutron_and_4d_bounce"]
    require(1.35 < hyb["dm_np_wg_hybrid_R1p6_MeV"] < 1.55, "waveguide hybrid Delta m_np near 1.47 MeV")
    require(1.57 < hyb["S_pinch_4D_grid3"] < 2.371 < hyb["S_pinch_4D_Richardson"], "4D Euclidean pinch action brackets 2.371")
    require(
        hyb["tau_n_end2end_CC_bracket_s"][0] < c["tau_n_exp_s"] < hyb["tau_n_end2end_CC_bracket_s"][1],
        "end-to-end 4D bounce neutron lifetime bracket must enclose 878.4 s",
    )

    nf = pnd["neutron_3body_sargent_fermi_lifetime"]
    xi0 = c["dm_np_exp_MeV"] / c["m_e_MeV"]
    require_close(nf["xi0_exp"], xi0, 1e-13, "beta-decay endpoint xi_0 = dm_np / m_e")
    f_exact = exact_sargent_fermi(xi0)
    u_max = math.acosh(xi0)
    f_simpson = simpson_integrate(
        lambda u: math.cosh(u) * (math.sinh(u) ** 2) * ((xi0 - math.cosh(u)) ** 2),
        0.0,
        u_max,
        3000,
    )
    require_close(nf["f_Fermi_bare"], f_exact, 1e-13, "closed-form 3-body Fermi integral")
    require_close(f_simpson, f_exact, 1e-11, "Simpson vs closed-form 3-body Fermi integral")

    def coulomb_fermi_u_integrand(u):
        if u <= 1e-14:
            return 0.0
        ch = math.cosh(u)
        sh = math.sinh(u)
        arg = 2.0 * math.pi * alpha_em * ch / sh
        denom = -math.expm1(-arg) if arg < 50.0 else 1.0
        return (arg / denom) * ch * (sh ** 2) * ((xi0 - ch) ** 2)

    f_coul_simpson = simpson_integrate(coulomb_fermi_u_integrand, 0.0, u_max, 3000)
    require_close(nf["f_Fermi_Coulomb"], f_coul_simpson, 1e-10, "Coulomb-corrected 3-body Fermi integral")
    me_mp_5 = (c["m_e_MeV"] / c["m_p_MeV"]) ** 5
    require_close(nf["me_over_Mp_5"], me_mp_5, 1e-29, "(m_e / M_p)^5 kinematic factor")
    tau0_bare = c["hbar_MeV_s"] / ((c["m_p_MeV"] / (2.0 * (math.pi ** 3))) * me_mp_5 * f_exact)
    tau0_coul = c["hbar_MeV_s"] / ((c["m_p_MeV"] / (2.0 * (math.pi ** 3))) * me_mp_5 * nf["f_Fermi_Coulomb"])
    require_close(nf["tau0_bare_s"], tau0_bare, 1e-18, "bare 3-body phase-space timescale tau_0")
    require_close(nf["tau0_Coulomb_s"], tau0_coul, 1e-18, "Coulomb 3-body phase-space timescale tau_0")
    require_close(nf["S_pinch_pi_over_2"], 0.5 * math.pi, 1e-15, "Euclidean neck-pinch action pi/2")
    s_tot = nf["S_WKB_l1_nonlinear"] + nf["S_WKB_l3_nonlinear"] + nf["S_pinch_pi_over_2"]
    require_close(nf["S_total_nonlinear"], s_tot, 1e-13, "total fission WKB + pinch action S = 9.808")
    s_req = 0.5 * math.log(c["tau_n_exp_s"] / tau0_coul)
    require_close(nf["S_required_for_878p4s"], s_req, 1e-13, "required action S_req = 10.608 for 878.4 s")
    tau_n_calc = tau0_coul * math.exp(2.0 * s_tot)
    require_close(nf["tau_n_nonlinear_s"], tau_n_calc, 1e-10, "3-body fission neutron lifetime 177.2 s")

    deut = pnd["deuteron_3D_two_center_and_coupled_SD"]
    pw = deut["pkg156_constrained_pair_well_chi_pi_over_2"]
    require(pw["d_over_R1_bracket"] == [2.8, 3.55], "Pkg156 pair minimum separation bracket mismatch")
    require(0.0213 < pw["well_depth_fraction_of_2E1_bracket"][0] < pw["well_depth_fraction_of_2E1_bracket"][1] < 0.0219, "Pkg156 pair well depth mismatch")
    pots = deut["relaxed_3D_orientational_potentials"]
    require([r["d_over_Rp"] for r in pots] == [2.0, 2.5, 3.5, 5.0], "3D deuteron potential grid mismatch")
    for row in pots:
        vc_calc = (row["V_par_MeV"] + 2.0 * row["V_perp_MeV"]) / 3.0
        vt_calc = (row["V_par_MeV"] - row["V_perp_MeV"]) / 3.0
        require_close(row["V_C_MeV"], vc_calc, 1e-12, f"V_C decomposition at d/Rp={row['d_over_Rp']}")
        require_close(row["V_T_MeV"], vt_calc, 1e-12, f"V_T decomposition at d/Rp={row['d_over_Rp']}")
        require(row["V_T_MeV"] < 0.0, f"V_T must be negative (prolate tensor channel) for d/Rp={row['d_over_Rp']} >= 2")
    dip_ratio = pots[-1]["V_par_MeV"] / pots[-1]["V_perp_MeV"]
    require_close(deut["asymptotic_dipole_ratio_Vpar_over_Vperp_at_5Rp"], dip_ratio, 1e-13, "dipole ratio V_par/V_perp at 5 R_p")
    require(-2.05 < dip_ratio < -1.85, f"3D asymptotic dipole ratio {dip_ratio} not near -2")

    sd = deut["coupled_3S1_3D1_observables"]
    require_close(sd["B_d_MeV"], 2.224575, 1e-6, "coupled (3S1, 3D1) deuteron binding energy")
    require(sd["S_wave_only_same_VC_MeV"] < 0.0, "pure S-wave channel without tensor coupling must be unbound")
    require_close(
        sd["B_d_MeV"] - sd["S_wave_only_same_VC_MeV"],
        sd["tensor_binding_boost_MeV"],
        1e-12,
        "tensor binding boost B_d - B_S",
    )
    require(2.0 < sd["r_d_charge_fm"] < 2.2, "deuteron charge radius out of physical corridor")
    require(4.0 < sd["P_D_pct"] < 8.0, "deuteron D-state probability out of physical corridor")
    require(sd["Q_d_fm2"] > 0.30, "deuteron quadrupole moment Q_d must be strictly positive (prolate)")
    w2_over_20 = (math.sqrt(8.0) / 20.0) * sd["uw_integral_fm2"] - sd["Q_d_fm2"]
    require(w2_over_20 > 0.02, "quadrupole D-wave norm subtraction (1/20)*int r^2 w^2 dr must be positive")


def audit_all_finite(obj, label="root"):
    if isinstance(obj, float):
        require(math.isfinite(obj), f"Non-finite float at {label}: {obj!r}")
    elif isinstance(obj, dict):
        for key, val in obj.items():
            audit_all_finite(val, f"{label}.{key}")
    elif isinstance(obj, list):
        for idx, val in enumerate(obj):
            audit_all_finite(val, f"{label}[{idx}]")


def github_slug(heading_text):
    """GitHub-compatible Markdown heading anchor slugger."""
    s = re.sub(r"\[([^\]]+)\]\([^)]*\)", r"\1", heading_text)
    s = s.replace("`", "")
    s = re.sub(r"[*_~]", "", s)
    s = s.strip().lower()
    out = []
    for ch in s:
        if ch == " ":
            out.append("-")
        elif ch in ("-", "_") or unicodedata.category(ch)[0] in ("L", "N"):
            out.append(ch)
    return "".join(out)


def collect_markdown_anchors(md_text):
    """Collect all GitHub heading anchors in a Markdown document outside fenced code blocks."""
    anchors = set()
    counts = {}
    in_code = False
    for line in md_text.splitlines():
        st = line.strip()
        if st.startswith("```"):
            in_code = not in_code
            continue
        if in_code:
            continue
        anchor = re.fullmatch(r'<a (?:id|name)="([A-Za-z0-9_.-]+)"></a>', st)
        if anchor:
            anchors.add(anchor.group(1))
        section_id = re.match(r'<section id="([A-Za-z0-9_.-]+)"(?: |>)', st)
        if section_id:
            anchors.add(section_id.group(1))
        m = re.match(r"^#{1,6}\s+(.+?)\s*#*\s*$", line)
        if m:
            base = github_slug(m.group(1))
            idx = counts.get(base, 0)
            counts[base] = idx + 1
            anchors.add(base if idx == 0 else f"{base}-{idx}")
    return anchors


def verify_markdown_anchors(repo_root, markdown_map):
    """Validate all intra-file and cross-file local Markdown links and #fragment anchors."""
    anchor_cache = {
        (repo_root / rel).resolve(): collect_markdown_anchors(txt)
        for rel, txt in markdown_map.items()
    }
    for relative_path, doc_text in markdown_map.items():
        doc_path = (repo_root / relative_path).resolve()
        doc_dir = doc_path.parent
        in_code = False
        for lineno, line in enumerate(doc_text.splitlines(), 1):
            st = line.strip()
            if st.startswith("```"):
                in_code = not in_code
                continue
            if in_code:
                continue
            for match in re.finditer(r"\]\(([^\s)]+)\)", line):
                raw_link = match.group(1)
                if ":" in raw_link.partition("#")[0]:
                    continue
                target, sep, frag = raw_link.partition("#")
                if target:
                    dest = doc_dir / target
                    require(dest.exists(), f"{relative_path}: missing local link {target}")
                    dest_resolved = dest.resolve()
                else:
                    dest_resolved = doc_path
                if sep and frag:
                    require(
                        dest_resolved.is_file(),
                        f"{relative_path}:{lineno}: anchor #{frag} targets non-file {raw_link}",
                    )
                    if dest_resolved not in anchor_cache:
                        anchor_cache[dest_resolved] = collect_markdown_anchors(
                            dest_resolved.read_text(encoding="utf-8")
                        )
                    require(
                        frag in anchor_cache[dest_resolved],
                        f"{relative_path}:{lineno}: broken Markdown anchor #{frag} in {raw_link}",
                    )


def parse_markdown_tables(md_text):
    """Parse all Markdown tables outside fenced code blocks into (section, headers, rows)."""
    tables = []
    sec = ""
    lines = md_text.splitlines()
    in_code = False
    i = 0
    while i < len(lines):
        line = lines[i]
        st = line.strip()
        if st.startswith("```"):
            in_code = not in_code
            i += 1
            continue
        if in_code:
            i += 1
            continue
        hm = re.match(r"^###\s+(.+)$", line)
        if hm:
            sec = hm.group(1).strip()
        if (
            st.startswith("|")
            and i + 1 < len(lines)
            and re.match(r"^\|\s*[-:]+\s*\|", lines[i + 1].strip())
        ):
            headers = [c.strip() for c in st.strip("|").split("|")]
            i += 2
            rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                rows.append([c.strip() for c in lines[i].strip().strip("|").split("|")])
                i += 1
            tables.append((sec, headers, rows))
            continue
        i += 1
    return tables


def verify_blind_09_dataset(data_dir):
    """Verify all pure-JSON mathematical formulas and provenance for data/blind_09_unique_laws.json."""
    data_path = data_dir / "blind_09_unique_laws.json"
    data = json.loads(data_path.read_text(encoding="utf-8"))
    audit_all_finite(data, "blind_09_unique_laws")

    prov = data["provenance"]
    require(prov["package_170"]["seal_commit"] == "1c8efe69c", "Pkg 170 seal commit mismatch")
    require(prov["package_171"]["seal_commit"] == "856fbc0b36", "Pkg 171 seal commit mismatch")
    require(prov["package_172"]["seal_commit"] == "d0a633b160", "Pkg 172 seal commit mismatch")
    require(prov["package_173"]["seal_commit"] == "8181eed071", "Pkg 173 seal commit mismatch")
    require(prov["paper_xlviii_version_doi"] == "10.5281/zenodo.25003685", "Paper XLVIII Version DOI mismatch in blind_09 JSON")
    require(prov["paper_xlviii_concept_doi"] == "10.5281/zenodo.25003684", "Paper XLVIII Concept DOI mismatch in blind_09 JSON")
    require(
        prov["paper_xlviii_manifest_sha256"] == "f1646feec422768446ecf6ebc55cc5d85ac6cbf2e7f826dab1cfb941cf625f03",
        "Paper XLVIII manifest SHA-256 mismatch in blind_09 JSON",
    )

    # --- Package 170 ---
    p170 = data["package_170"]
    leg170 = p170["legendre_asymmetry_and_3d_integrals"]
    u1_exact = (2.0 / 3.0) * math.sqrt(math.pi) * (math.gamma(0.25) ** 2)
    require_close(leg170["U1_alpha0_exact_gamma_formula"], u1_exact, 1e-13, "170.1 U1(0) Gamma formula")
    for row in leg170["U1_quadrature"]:
        require(row["abs_error"] < 6e-15, f"170.1 U1 error too large at alpha={row['alpha']}")
        require_close(row["U1"], row["reference_exact"], 1e-13, f"170.1 U1 vs ref alpha={row['alpha']}")
    for row in leg170["axis_difference_samples"]:
        if row["alpha"] == 0.0:
            require(row["H_0X_minus_HX0"] == 0.0, "170.1 alpha=0 axis diff must be zero")
        else:
            require(row["H_0X_minus_HX0"] > 0.0, f"170.1 alpha>0 axis diff must be > 0 at alpha={row['alpha']}")
            d = 1.0 + 2.0 * row["alpha"]
            lead = row["alpha"] * (row["X"] ** 6) / (4.0 * d * d)
            require_close(row["H_0X_minus_HX0"] / lead, row["ratio_to_leading_sixth"], 1e-9, f"170.1 X^6 ratio alpha={row['alpha']}")

    tr170 = p170["rank2_pullback_trace_and_inversion"]
    require(tr170["jet_counts_verified"] == {"d3": 1200, "d4": 1200}, "170.2 jet counts mismatch")
    require(tr170["max_sigma3_d3"] < 1e-14 and tr170["max_sigma3_d4"] < 1e-14, "170.2 rank-2 sigma3 too large")
    for row in tr170["inversion_roots"]:
        a = row["alpha"]
        ec_exact = 1.0 + 4.0 * a - 2.0 * math.sqrt(2.0 * a * (1.0 + 2.0 * a))
        require_close(row["epsilon_crit"], ec_exact, 1e-13, f"170.2 eps_crit alpha={a}")
        require_close(row["u_inv"], row["u_inv_independent"], 1e-11, f"170.2 u_inv alpha={a} eps={row['epsilon']}")

    fl170 = p170["twospeed_dispersion_and_prescribed_floquet"]
    for row in fl170["dispersion_extrema_and_kres"]:
        a = row["alpha"]
        bmax = row["bmax"]
        smax = math.sqrt(bmax)
        require_close(1.0 - 3.0 * smax * smax - 4.0 * a * (smax ** 3), 0.0, 1e-11, f"170.3 bmax root alpha={a}")
        k_lim_ex = math.sqrt(4.0 + 2.0 / a)
        k_res2_ex = 4.0 + 2.0 / (a * ((1.0 / 3.0) ** 1.5))
        k_res_ex = math.sqrt(k_res2_ex)
        require_close(row["klimit"], k_lim_ex, 1e-12, f"170.3 klimit alpha={a}")
        require_close(row["kres"], k_res_ex, 1e-11, f"170.3 kres alpha={a}")
        require_close(row["kres_squared"], k_res2_ex, 1e-9, f"170.3 kres_squared alpha={a}")
    a_ref = 0.003095
    b_ref = 1.0 / 3.0
    c2_ref = b_ref * (1.0 + 2.0 * a_ref * math.sqrt(b_ref)) / (1.0 + 2.0 * a_ref * (b_ref ** 1.5))
    kres2_ref = 4.0 + 2.0 / (a_ref * (b_ref ** 1.5))
    slope_exact = (2.0 * math.pi * (1.0 - b_ref) / (c2_ref * kres2_ref)) * (
        1.0 + (1.0 - b_ref) / (b_ref * (1.0 + 2.0 * a_ref * math.sqrt(b_ref)))
    )
    require_close(fl170["exact_floquet_limit_slope_b1third_a0p003095"], slope_exact, 1e-14, "170.3 exact Floquet slope")
    for row in fl170["harmonic_comparison"]:
        if row["alpha"] == 0.0:
            require(abs(row["slope_3harm"]) < 1e-9, f"170.3 alpha=0 must be neutral at eps={row['eps']}")
        elif abs(row["eps"] - 0.00125) < 1e-12:
            require_close(row["slope_3harm"], slope_exact, 1e-6, "170.3 finest Floquet slope vs exact limit")

    sc170 = p170["scaling_equipartition_and_b_sensitivity"]
    require(sc170["fixed_profile_limit_f_alphaD"] == 0.5 and sc170["fixed_profile_limit_kappa_b"] == 0.75, "170.4 limits mismatch")
    for row in sc170["witnesses_alpha_1e_5"]:
        a = row["alpha"]
        require_close(row["kappa_b"], row["kappa_fd_fine"], 6e-11, f"170.4 kappa FD match {row['profile']}")
        if row["profile"] in ("hopf", "gauss"):
            require_close(row["f_alphaD"], 0.5 + a / (1.0 + 2.0 * a), 1e-14, f"170.4 exact f_alphaD {row['profile']}")
            require_close(row["kappa_b"], 0.75 + a / (2.0 * (1.0 + 2.0 * a)), 1e-14, f"170.4 exact kappa {row['profile']}")

    # --- Package 171 ---
    p171 = data["package_171"]
    w171 = p171["transition_wall_and_cartesian_drift"]
    require(w171["beltrami_wall_count"] == 20 and w171["max_beltrami_error"] < 1e-50, "171.1 wall precision mismatch")
    for row in w171["cartesian_drift_n1921_t32"]:
        require(row["min_D"] > 0.5, f"171.1 wall min_D <= 0.5 at delta={row['tilt_delta']}")
        if row["tilt_delta"] == 0.0:
            require(abs(row["x_end_t32"]) < 1e-13, "171.1 unperturbed wall must stay stationary")

    wi171 = p171["periodic_winding_and_reversible_unwinding"]
    rates = wi171["exact_linear_growth_rates_k1p5_q0p5"]
    require_close(rates["determinantal_sqrt_8_over_13"], math.sqrt(8.0 / 13.0), 1e-15, "171.2 sqrt(8/13)")
    require_close(rates["quadratic_s2_sqrt_2"], math.sqrt(2.0), 1e-15, "171.2 sqrt(2)")

    c171 = p171["quartic_jacobian_and_cumulant_jump"]
    require(c171["exact_limit_alpha0"] == 3.0 and c171["exact_limit_alpha_pos"] == 2.5, "171.3 cumulant jump 3 vs 5/2 mismatch")
    for peak, encl in zip(c171["interior_peaks"], c171["rigorous_lower_enclosures"]):
        require(peak["alpha"] == encl["alpha"], "171.3 peak/enclosure alpha alignment mismatch")
        require(encl["C_lower_bound"] > 2.5, f"171.3 lower enclosure must exceed 5/2 at alpha={peak['alpha']}")
        if abs(peak["alpha"] - 0.003095) < 1e-12:
            require(encl["C_lower_bound"] > 2.90, "171.3 alpha=0.003095 lower enclosure must exceed 2.90")
        require(peak["C_peak"] > encl["C_lower_bound"] and peak["curvature_d2C_dlogtau2"] < 0.0, "171.3 peak consistency failed")

    n171 = p171["null_cone_nilpotent_and_standing_shift"]
    require(n171["null_480_checks_max_det_minus_1"] < 1e-14 and n171["null_480_checks_max_div_J"] < 1e-11, "171.4 null-cone residuals too large")
    for row in n171["standing_richardson_n128"]:
        c2_ex = -1.0 / (4.0 * (1.0 + 2.0 * row["alpha"]))
        require_close(row["c2_exact"], c2_ex, 1e-15, f"171.4 c2 exact alpha={row['alpha']}")
        require_close(row["c2_measured"], c2_ex, 2e-6, f"171.4 c2 measured alpha={row['alpha']}")

    # --- Package 172 ---
    p172 = data["package_172"]
    b172 = p172["beltrami_core_finite_alpha_saturation"]
    for row in b172["ceilings"]:
        a = row["alpha"]
        y = math.sqrt(row["X_ceiling_exact"])
        require_close(y ** 3 - 2.0 * y, 1.0 / a, 1e-10, f"172.1 Beltrami ceiling cubic alpha={a}")

    l172 = p172["global_legendre_clamp_diffeomorphism"]
    for row in l172["samples"]:
        a = row["alpha"]
        p = row["p"]
        u = 1.0 - row["delta_defect"]
        require(0.0 < u < 1.0, f"172.2 velocity clamp violated at alpha={a} p={p}")
        p_calc = u * ((1.0 - u * u) ** -0.5 + 2.0 * a) / (1.0 + 2.0 * a)
        require_close(p_calc, p, 1e-9, f"172.2 inverse Legendre g(u)=p at alpha={a} p={p}")

    g172 = p172["subcritical_gauge_reciprocity_and_comoving_rectification"]
    r_exact_calc = math.exp(g172["int_2gammaAvs_over_C_quad"])
    require_close(g172["R_exact_comoving"], r_exact_calc, 1e-10, "172.3 R_exact = exp(2*int gamma*A*v_s/C)")
    require(g172["R_exact_lab_damping"] == 1.0 and g172["layer_C_min"] > 0.37, "172.3 layer subcriticality mismatch")
    for row in g172["harmonic_layer_rows"]:
        target_ratio = 1.0 if row["sigma"] == 0 else g172["R_exact_comoving"]
        require_close(row["ratio_shoot"], target_ratio, 1e-8, f"172.3 harmonic ratio w={row['omega']} sigma={row['sigma']}")
    for row in g172["time_domain_pulse_n4800"]:
        if row["gamma"] > 0.0:
            target = 1.0 if row["sigma"] == 0 else g172["R_exact_comoving"]
            require_close(row["ratio_Tplus_over_Tminus"], target, 2e-3, f"172.3 pulse ratio sigma={row['sigma']}")

    z172 = p172["zero_threshold_trace_and_radial_winding_metric"]
    for row in z172["static_1d_trace_samples"]:
        a = row["alpha"]
        u = row["u"]
        s = math.sqrt(1.0 + u)
        sig_ex = -(u * u) / ((1.0 + 2.0 * a) * s * ((s + 1.0) ** 2))
        require(row["sigma_stable"] < 0.0, f"172.4 1D trace must be strictly negative at alpha={a} u={u}")
        require_close(row["sigma_stable"], sig_ex, 1e-12 * max(1.0, abs(sig_ex)), f"172.4 1D trace identity alpha={a} u={u}")
    for row in z172["radial_bvp_stages800"]:
        b = 1.0 - row["a"] ** 2
        f_prime_b = (0.5 / math.sqrt(b) + row["alpha"]) / (1.0 + 2.0 * row["alpha"])
        require_close(row["area_integral"], 2.0 * math.pi, 1e-12, f"172.4 radial area 2*pi a={row['a']}")
        require_close(row["D0"], (1.0 + row["core_slope_c"] ** 2) ** 2, 1e-12, f"172.4 D0=(1+c^2)^2 a={row['a']}")
        require_close(row["exact_log_slope_2pi_Fprime_b"], 2.0 * math.pi * f_prime_b, 1e-12, f"172.4 log slope a={row['a']}")
        slope_tol = 0.005 if row["R"] >= 35.0 else 0.010
        require(abs(row["outer_log_slope"] - row["exact_log_slope_2pi_Fprime_b"]) < slope_tol, f"172.4 outer slope mismatch a={row['a']} R={row['R']}")
    for row in z172["principal_symbol_cones"]:
        b = 1.0 - row["a"] ** 2
        require_close(row["center_axial_speed"], 1.0, 1e-14, f"172.4 c_z(0)=1 a={row['a']}")
        require(all(0.0 < cr < 1.0 for cr in row["center_radial_speeds"]), f"172.4 radial core speed >= 1 a={row['a']}")
        require(row["max_characteristic_speed"] <= 1.0 + 1e-12, f"172.4 superluminal speed a={row['a']}")
        require_close(row["axial_to_slow_ratio"], 1.0 / math.sqrt(b), 1e-12, f"172.4 ratio 1/sqrt(b) a={row['a']}")

    # --- Package 173 ---
    p173 = data["package_173"]
    f173 = p173["floquet_steepening_competition"]
    require_close(f173["small_alpha_threshold_bc"], 5.0 / 6.0, 1e-15, "173.1 threshold b_c = 5/6")
    require_close(f173["common_strict_slice_t_over_tb"], 0.7421875, 1e-15, "173.1 common strict slice 0.7421875")
    for row in f173["competition_table"]:
        b = row["b"]
        a = row["alpha"]
        lam_ex = 3.0 * a * ((1.0 - b) ** 1.5) / (((1.0 + 2.0 * a * (b ** 1.5)) ** 1.5) * math.sqrt(1.0 + 2.0 * a * math.sqrt(b)))
        ncomp_ex = ((1.0 + 2.0 * a * (b ** 1.5)) ** 2) / (6.0 * (1.0 - b) * (1.0 + 2.0 * a * math.sqrt(b)))
        require_close(row["Lambda"], lam_ex, 1e-12, f"173.1 exact Lambda(a={a}, b={b})")
        require_close(row["N_comp"], ncomp_ex, 1e-12, f"173.1 exact N_comp(a={a}, b={b})")
    peak_rows = f173["peak_detuning_45digit_b0p95_a0p05_eps0p001"]
    require(len(peak_rows) == 4, "173.1 peak 45-digit check must have 4 rows")
    require(peak_rows[1]["gamma_float"] > peak_rows[0]["gamma_float"], "173.1 detuned peak must strictly exceed unmodulated resonance")
    require_close(peak_rows[1]["gamma_float"] - peak_rows[0]["gamma_float"], 4.7235e-11, 1e-13, "173.1 detuning gain 4.7235e-11")
    for row in f173["free_two_component_long_n256_4096"]:
        require(row["H_error_to_slice"] < 1e-8, f"173.1 strict energy budget failed at b={row['b']} a={row['alpha']}")
        if abs(row["b"] - 0.9) < 1e-9:
            require(row["amplification"] > math.e, "173.1 b=0.90 amplification must exceed e")
        if abs(row["b"] - 0.95) < 1e-9:
            require(row["amplification"] > math.e ** 2, "173.1 b=0.95 amplification must exceed e^2")

    c173 = p173["constrained_lattice_cumulants"]
    require_close(c173["compact_sphere_universal_limit"], 2.0, 1e-15, "173.2 compact sphere limit 2.0")
    for row in c173["marginal_N2_log_beta_1e_8"]:
        if row["alpha"] == 0.0:
            require_close(row["beta4_Z_over_8pi3"], row["exact_alpha0"], 1e-10, "173.2 N=2 alpha=0 exact log check")
    c3_tau3 = None
    c3_tau5 = None
    for row in c173["planar_N3_quadrature_order80"]:
        if abs(row["alpha"] - 0.003095) < 1e-12 and row["tau"] == 3.0:
            c3_tau3 = row["c3"]
        if abs(row["alpha"] - 0.003095) < 1e-12 and row["tau"] == 5.0:
            c3_tau5 = row["c3"]
    require(c3_tau3 is not None and c3_tau5 is not None and c3_tau3 > 2.35 > c3_tau5, "173.2 flat triangle c3(3)>2.35>c3(5) failed")
    for row in c173["metropolis_chains_tau5000"]:
        if row["geometry"] == "sphere":
            require(abs(row["c_mean"] - 2.0) < 1e-3, f"173.2 compact S^2 chain must approach 2.0 within 1e-3 at N={row['N']} a={row['alpha']}")
            require(abs(row["z_score_vs_limit"]) > 3.0, f"173.2 compact S^2 chain finite-tau bias > 3 SE check at N={row['N']} a={row['alpha']}")
        else:
            lim = (3.0 - 2.0 / row["N"]) if row["alpha"] == 0.0 else (2.5 - 1.0 / row["N"])
            require(abs(row["c_mean"] - lim) < 0.05, f"173.2 flat chain N={row['N']} a={row['alpha']} far from limit {lim}")

    t173 = p173["global_topological_lower_bound"]
    require(t173["asymptotic_f_alphaD_limit"] == 0.5 and t173["asymptotic_kappa_pm_limit"] == 0.75, "173.3 limits mismatch")
    for row in t173["three_param_witness_n80"]:
        require(abs(abs(row["H"]) - row["m"]) < 1e-11, f"173.3 Hopf invariant mismatch m={row['m']}")
        require(row["E_over_AMGM"] >= 1.0, f"173.3 E/AM-GM lower bound violated at m={row['m']} a={row['alpha']}")
        require(0.5 < row["f_alphaD"] < 0.52 and 0.75 < row["kappa"] < 0.76, f"173.3 (f, kappa) out of range at m={row['m']} a={row['alpha']}")
    for m_val in (1, 2):
        sub = [r for r in t173["alpha0_linear_collapse_n80"] if r["m"] == m_val]
        require(len(sub) == 4, f"173.3 alpha=0 collapse count mismatch m={m_val}")
        ratios = [r["E"] / r["lambda"] for r in sub]
        if m_val == 1:
            for ratio in ratios[1:]:
                require_close(ratio, ratios[0], 1e-11, "173.3 m=1 exact Hopf E/lambda")
        else:
            for j in range(len(ratios) - 1):
                require(ratios[j] > ratios[j + 1] > 0.0, f"173.3 m=2 E/lambda must decrease toward lambda->0 limit J_1 at step {j}")
            require_close(ratios[-1], ratios[0], 1e-3 * ratios[0], "173.3 m=2 small-lambda asymptotic E/lambda")

    s173 = p173["characteristic_null_scattering"]
    for row in s173["scattering_n2048_equal_width"]:
        require(abs(row["dER_over_ER"]) < 1e-13 and abs(row["dEL_over_EL"]) < 1e-13, f"173.4 zero energy exchange violated at a={row['alpha']} eta={row['eta']}")
        if row["alpha"] == 0.0:
            require_close(row["delta_xR_over_HL"], -1.0, 1e-10, "173.4 alpha=0 exact rigid shift -1.0")
            require(row["delta_shape"] < 1e-11, f"173.4 alpha=0 shape distortion must vanish: {row['delta_shape']}")
    pw = s173["parity_exponents_n2048"]
    require_close(pw["p_alpha"], 1.0, 0.01, "173.4 linear alpha exponent p_alpha ~ 1")
    require_close(pw["q_even"], 6.0, 0.005, "173.4 even parity exponent q_even ~ 6")
    require_close(pw["q_asym"], 4.0, 0.03, "173.4 asymmetric parity exponent q_asym ~ 4")
    require(pw["coeff_rel_err_A0p10"] < 0.01, "173.4 fifth-order coefficient rel error at A=0.10 >= 1%")
    return data


def verify_blind_09_doc_binding(repo_root, data):
    """Enforce row-and-column binding, ordered multi-value cells, key header parameters, and cross-file DOI consistency for BLIND_09."""
    doc_path = repo_root / "docs" / "BLIND_09_UNIQUE_L_ALPHA_STRUCTURAL_LAWS.md"
    doc_text = doc_path.read_text(encoding="utf-8")
    b00_text = (repo_root / "docs" / "BLIND_00_DETERMINANTAL_S2_MODEL.md").read_text(encoding="utf-8")
    index_text = (repo_root / "archive/v4/V4_INDEX.md").read_text(encoding="utf-8")
    citation_text = (repo_root / "CITATION.cff").read_text(encoding="utf-8")

    require("10.5281/zenodo.25003685" in doc_text, "BLIND_09 missing live Paper XLVIII Version DOI 10.5281/zenodo.25003685")
    require("10.5281/zenodo.25003684" in doc_text, "BLIND_09 missing live Paper XLVIII Concept DOI 10.5281/zenodo.25003684")
    require("cef9167c" not in doc_text, "BLIND_09 still contains stale pre-GO Paper XLVIII bundle hash cef9167c")
    require("[PENDING PACKAGE 173" not in doc_text, "BLIND_09 still contains stale PENDING PACKAGE 173 placeholder")

    # Full cross-file staging-vs-release DOI consistency check across BLIND_09, BLIND_00, archive/v4/V4_INDEX.md, and CITATION.cff.
    concept_match = re.search(r"^\*\*Concept DOI:\*\*\s*(.+)$", doc_text, re.MULTILINE)
    require(concept_match is not None, "BLIND_09 missing **Concept DOI:** metadata header line")
    concept_val = concept_match.group(1).strip()
    ver_match = re.search(r'^version:\s*"([^"]+)"', citation_text, re.MULTILINE)
    require(ver_match is not None, "CITATION.cff missing quoted version field")
    citation_version = ver_match.group(1)

    live_doi_re = re.compile(r"10\.5281/zenodo\.(\d{7,})")
    pending_doi_re = re.compile(r"(?:\[PENDING[^\]]*\]|PENDING\s+(?:CERN\s+)?ZENODO)")
    is_staging_concept = concept_val == "`[PENDING ZENODO CONCEPT DOI — BLIND_09]`"
    live_match = live_doi_re.search(concept_val)
    if is_staging_concept:
        require(
            "[PENDING CERN ZENODO DOI MINTING" in doc_text,
            "BLIND_09 staging Concept DOI requires explicit PENDING CERN ZENODO DOI MINTING notice",
        )
        require(
            "[PENDING ZENODO CONCEPT DOI — BLIND_09]" in b00_text,
            "Cross-file DOI mismatch: BLIND_09 is in staging mode but BLIND_00 lacks BLIND_09 PENDING marker",
        )
        require(
            "[PENDING ZENODO DOI" in index_text,
            "Cross-file DOI mismatch: BLIND_09 is in staging mode but archive/v4/V4_INDEX.md lacks PENDING ZENODO DOI marker",
        )
        require(
            citation_version.endswith("-staging"),
            f"Cross-file DOI mismatch: BLIND_09 is in staging mode but CITATION.cff version is not -staging: {citation_version!r}",
        )
        require(
            pending_doi_re.search(citation_text) is not None,
            "Cross-file DOI mismatch: BLIND_09 is in staging mode but CITATION.cff lacks PENDING placeholder",
        )
    else:
        require(
            live_match is not None and "[PENDING" not in concept_val,
            f"BLIND_09 Concept DOI invalid (expected staging placeholder or live 10.5281/zenodo.<7+ digits>): {concept_val!r}",
        )
        minted_doi = live_match.group(0)
        reserved_other = set(CONCEPT_DOIS) | {
            "10.5281/zenodo.24867801",
            "10.5281/zenodo.24872398",
            "10.5281/zenodo.24889253",
            "10.5281/zenodo.24906868",
            "10.5281/zenodo.24918345",
            "10.5281/zenodo.24933358",
            "10.5281/zenodo.24945848",
            "10.5281/zenodo.24968799",
            "10.5281/zenodo.24976562",
            "10.5281/zenodo.25003311",
            "10.5281/zenodo.25003312",
            "10.5281/zenodo.25003684",
            "10.5281/zenodo.25003685",
        }
        require(
            minted_doi not in reserved_other,
            f"BLIND_09 live Concept DOI collides with an existing record DOI: {minted_doi}",
        )
        for rel_name, companion_text in (
            ("docs/BLIND_00_DETERMINANTAL_S2_MODEL.md", b00_text),
            ("archive/v4/V4_INDEX.md", index_text),
            ("CITATION.cff", citation_text),
        ):
            require(
                minted_doi in companion_text,
                f"Cross-file DOI mismatch: minted BLIND_09 DOI {minted_doi} missing from {rel_name}",
            )
        for rel_name, check_text in (
            ("docs/BLIND_09_UNIQUE_L_ALPHA_STRUCTURAL_LAWS.md", doc_text),
            ("docs/BLIND_00_DETERMINANTAL_S2_MODEL.md", b00_text),
            ("archive/v4/V4_INDEX.md", index_text),
            ("CITATION.cff", citation_text),
        ):
            m_pend = pending_doi_re.search(check_text)
            require(
                m_pend is None,
                f"Cross-file DOI mismatch: release mode still contains PENDING placeholder in {rel_name}: {m_pend.group(0) if m_pend else ''}",
            )
        require(
            "-staging" not in citation_version,
            f"Cross-file DOI mismatch: release mode still contains -staging in CITATION.cff version: {citation_version!r}",
        )

    tables = parse_markdown_tables(doc_text)
    require(len(tables) == 19, f"BLIND_09 expected 19 Markdown tables (17 numeric + 2 ledgers), found {len(tables)}")
    for t_idx, (_, hdr, rows) in enumerate(tables):
        for r_idx, row in enumerate(rows):
            require(
                len(row) == len(hdr),
                f"BLIND_09 table T{t_idx:02d} row {r_idx} column count {len(row)} != header count {len(hdr)}",
            )

    def require_header_param(table_idx, col_idx, pattern, label, is_regex=False):
        _, hdr, _ = tables[table_idx]
        require(0 <= col_idx < len(hdr), f"BLIND_09 header index {col_idx} out of range ({label})")
        cell = hdr[col_idx]
        matched = (re.search(pattern, cell) is not None) if is_regex else (pattern in cell)
        require(
            matched,
            f"BLIND_09 table header mismatch ({label}): expected {pattern!r} in T{table_idx:02d} col {col_idx}, got {cell!r}",
        )

    def require_cell_token(row_cells, col_idx, token, label):
        require(0 <= col_idx < len(row_cells), f"BLIND_09 column index {col_idx} out of range ({label})")
        cell = row_cells[col_idx]
        require(
            f"`{token}`" in cell,
            f"BLIND_09 table cell mismatch ({label}): expected token `{token}` in col {col_idx}, got {cell!r}",
        )

    math_tick_re = re.compile(r"\$`[^`]+`\$")
    plain_tick_re = re.compile(r"`([^`]+)`")

    def require_cell_tokens_in_order(row_cells, col_idx, tokens, label, exact_plain_list=True):
        require(0 <= col_idx < len(row_cells), f"BLIND_09 column index {col_idx} out of range ({label})")
        cell = row_cells[col_idx]
        expected_list = list(tokens)
        if exact_plain_list:
            actual_list = plain_tick_re.findall(math_tick_re.sub("", cell))
            require(
                actual_list == expected_list,
                f"BLIND_09 ordered cell token mismatch ({label}): expected exact ordered tokens {expected_list!r} in col {col_idx}, got {actual_list!r} from {cell!r}",
            )
            return
        pos = 0
        for tok in expected_list:
            needle = f"`{tok}`"
            found = cell.find(needle, pos)
            require(
                found != -1,
                f"BLIND_09 ordered cell token mismatch ({label}): expected ordered sequence {expected_list!r} in col {col_idx}, failed on {needle!r} from offset {pos} in {cell!r}",
            )
            pos = found + len(needle)

    def find_row(table_idx, pred, label):
        _, _, rows = tables[table_idx]
        matches = [r for r in rows if pred(r)]
        require(len(matches) == 1, f"BLIND_09 table T{table_idx:02d} row lookup failed ({label}): {len(matches)} matches")
        return matches[0]

    def fmt_alpha(a):
        return f"{a}"

    # Verify key numerical header parameters across all 17 numeric tables (T00-T16).
    f173_hdr = data["package_173"]["floquet_steepening_competition"]
    slice_str = f"{f173_hdr['common_strict_slice_t_over_tb']}"
    require_header_param(0, 1, "32-panel", "T00 32-panel quadrature")
    require_header_param(0, 3, "(0, 0.1)", "T00 X=0.1 axis diff")
    require_header_param(0, 4, "X = 0.1", "T00 X=0.1 ratio")
    require_header_param(1, 2, r"\\varepsilon = 0\.01(?![0-9])", "T01 eps=0.01", is_regex=True)
    require_header_param(1, 3, r"\\varepsilon = 0\.1(?![0-9])", "T01 eps=0.1", is_regex=True)
    require_header_param(1, 4, r"\\varepsilon = 0\.25(?![0-9])", "T01 eps=0.25", is_regex=True)
    require_header_param(1, 5, r"\\varepsilon = 0\.5(?![0-9])", "T01 eps=0.5", is_regex=True)
    require_header_param(2, 3, "(1/3, \\alpha)", "T02 b=1/3")
    require_header_param(3, 3, "3-harmonic", "T03 3-harmonic")
    require_header_param(4, 0, r"\\alpha = 10\^\{-5\}", "T04 alpha=1e-5", is_regex=True)
    require_header_param(4, 0, r"n = 128(?![0-9])", "T04 n=128", is_regex=True)
    require_header_param(5, 0, r"n = 1921(?![0-9])", "T05 n=1921", is_regex=True)
    require_header_param(5, 1, "[16,24]", "T05 window [16,24]")
    require_header_param(5, 2, "[24,32]", "T05 window [24,32]")
    require_header_param(5, 3, "x(32)", "T05 x(32)")
    require_header_param(6, 0, "k = 1.5, q = 0.5", "T06 k=1.5 q=0.5")
    require_header_param(6, 4, "[14, 20]", "T06 window [14, 20]")
    require_header_param(7, 1, "2 quadratures", "T07 2 quadratures")
    require_header_param(8, 1, "-1/[4(1+2\\alpha)]", "T08 exact c2")
    require_header_param(8, 2, r"n = 128(?![0-9])", "T08 n=128", is_regex=True)
    require_header_param(8, 2, "4 full periods", "T08 4 full periods")
    require_header_param(9, 2, r"b = 0\.01(?![0-9])", "T09 b=0.01", is_regex=True)
    require_header_param(9, 3, r"b = 10\^\{-8\}", "T09 b=1e-8", is_regex=True)
    require_header_param(10, 4, "1-term", "T10 1-term")
    require_header_param(10, 5, "2-term", "T10 2-term")
    require_header_param(10, 6, "3-term", "T10 3-term")
    require_header_param(12, 0, r"R = 35(?![0-9])", "T12 R=35", is_regex=True)
    require_header_param(12, 0, "`800`", "T12 800 stages")
    require_header_param(
        13,
        4,
        rf"t/t_b\s*=\s*(?<![0-9.]){re.escape(slice_str)}(?![0-9])",
        f"T13 amplification slice t/t_b={slice_str}",
        is_regex=True,
    )
    require_header_param(15, 0, r"N = 80(?![0-9])", "T15 N=80", is_regex=True)
    require_header_param(16, 5, "5th-order", "T16 5th-order")

    # T00: §1.1 Legendre U1 & axis difference
    p170 = data["package_170"]
    leg170 = p170["legendre_asymmetry_and_3d_integrals"]
    axis_by_a = {r["alpha"]: r for r in leg170["axis_difference_samples"]}
    for row in leg170["U1_quadrature"]:
        a = row["alpha"]
        trow = find_row(0, lambda r, k=f"`{fmt_alpha(a)}`": r[0] == k, f"T00 alpha={a}")
        require_cell_token(trow, 1, f"{row['U1']:.10f}", f"T00 170.1 U1 alpha={a}")
        require_cell_token(trow, 2, f"{row['abs_error']:.2e}", f"T00 170.1 err alpha={a}")
        arow = axis_by_a[a]
        if a == 0.0:
            require_cell_token(trow, 3, "0.0", "T00 170.1 axis diff alpha=0")
        else:
            require_cell_token(trow, 3, f"{arow['H_0X_minus_HX0']:.8e}", f"T00 170.1 axis diff alpha={a}")
            require_cell_token(trow, 4, f"{arow['ratio_to_leading_sixth']:.6f}", f"T00 170.1 axis ratio alpha={a}")

    # T01: §1.2 Rank-2 trace inversion
    eps_col_map = {0.01: 2, 0.1: 3, 0.25: 4, 0.5: 5}
    for row in p170["rank2_pullback_trace_and_inversion"]["inversion_roots"]:
        a = row["alpha"]
        trow = find_row(1, lambda r, k=f"`{fmt_alpha(a)}`": r[0] == k, f"T01 alpha={a}")
        require_cell_token(trow, 1, f"{row['epsilon_crit']:.8f}", f"T01 170.2 eps_crit alpha={a}")
        require_cell_token(trow, eps_col_map[row["epsilon"]], f"{row['u_inv']:.6f}", f"T01 170.2 u_inv alpha={a} eps={row['epsilon']}")

    # T02 & T03: §1.3 Two-speed dispersion & Floquet harmonic convergence
    fl170 = p170["twospeed_dispersion_and_prescribed_floquet"]
    for row in fl170["dispersion_extrema_and_kres"]:
        a = row["alpha"]
        trow = find_row(2, lambda r, k=f"`{fmt_alpha(a)}`": r[0] == k, f"T02 alpha={a}")
        require_cell_token(trow, 1, f"{row['bmax']:.8f}", f"T02 170.3 bmax alpha={a}")
        require_cell_token(trow, 2, f"{row['klimit']:.6f}", f"T02 170.3 klimit alpha={a}")
        require_cell_token(trow, 3, f"{row['kres']:.8f}", f"T02 170.3 kres alpha={a}")
    for row in fl170["harmonic_comparison"]:
        if row["alpha"] > 0.0:
            eps_s = f"`{row['eps']}`"
            trow = find_row(3, lambda r, k=eps_s: r[0] == k, f"T03 eps={row['eps']}")
            require_cell_token(trow, 1, f"{row['k_peak_1harm_over_kres']:.7f}", f"T03 170.3 x1 eps={row['eps']}")
            require_cell_token(trow, 2, f"{row['k_peak_3harm_over_kres']:.7f}", f"T03 170.3 x3 eps={row['eps']}")
            require_cell_token(trow, 3, f"{row['slope_3harm']:.8f}", f"T03 170.3 slope3 eps={row['eps']}")

    # T04: §1.4 Scale equipartition
    for row in p170["scaling_equipartition_and_b_sensitivity"]["witnesses_alpha_1e_5"]:
        prof = row["profile"]
        trow = find_row(4, lambda r, k=f"`{prof}`": k in r[0], f"T04 profile={prof}")
        require_cell_token(trow, 1, f"{row['lambda_star']:.8f}", f"T04 170.4 lam {prof}")
        require_cell_token(trow, 2, f"{row['f_alphaD']:.8f}", f"T04 170.4 f {prof}")
        require_cell_token(trow, 3, f"{row['kappa_b']:.8f}", f"T04 170.4 kappa {prof}")
        require_cell_token(trow, 4, f"{row['kappa_fd_fine']:.8f}", f"T04 170.4 kappa_fd {prof}")

    # T05: §2.1 Beltrami wall Cartesian drift
    p171 = data["package_171"]
    for row in p171["transition_wall_and_cartesian_drift"]["cartesian_drift_n1921_t32"]:
        d_s = f"`{row['tilt_delta']}`"
        trow = find_row(5, lambda r, k=d_s: r[0] == k, f"T05 delta={row['tilt_delta']}")
        require_cell_token(trow, 1, f"{row['v_window_16_24']:.6f}", f"T05 171.1 v16 delta={row['tilt_delta']}")
        require_cell_token(trow, 2, f"{row['v_window_24_32']:.6f}", f"T05 171.1 v24 delta={row['tilt_delta']}")
        require_cell_token(trow, 3, f"{row['x_end_t32']:.6f}", f"T05 171.1 xend delta={row['tilt_delta']}")
        require_cell_token(trow, 4, f"{row['min_D']:.6f}", f"T05 171.1 minD delta={row['tilt_delta']}")

    # T06: §2.2 Periodic winding & unwinding
    wi171 = p171["periodic_winding_and_reversible_unwinding"]
    for row in wi171["rotating_frame_n800_det"]:
        key_word = "Determinantal rotating frame" if row["kind"] == 1 else "Quadratic"
        trow = find_row(6, lambda r, kw=key_word: kw in r[0], f"T06 kind={row['kind']}")
        require_cell_token(trow, 2, f"{row['gamma_linear']:.8f}", f"T06 171.2 gamma kind={row['kind']}")
        require_cell_tokens_in_order(
            trow,
            3,
            [f"[{w[0]:.1f}, {w[1]:.1f}]" for w in row["flip_windows"]],
            f"T06 171.2 flip_windows kind={row['kind']}",
        )
        require_cell_token(trow, 4, f"{row['post_trace_14_20']:.6f}", f"T06 171.2 post_trace kind={row['kind']}")
        require_cell_token(trow, 5, f"{row['min_D']:.6f}", f"T06 171.2 min_D kind={row['kind']}")
    for row in wi171["lab_fourier_n320_det"]:
        eps_tok = f"`{row['eps']}`"
        trow = find_row(6, lambda r, et=eps_tok: ("lab Fourier" in r[0] and r[1] == et), f"T06 fourier eps={row['eps']}")
        require_cell_tokens_in_order(
            trow,
            3,
            [f"[{w[0]:.1f}, {w[1]:.1f}]" for w in row["flip_windows"]],
            f"T06 171.2 fourier flip_windows eps={row['eps']}",
        )
        require_cell_token(trow, 4, f"{row['post_trace_14_20']:.6f}", f"T06 171.2 fourier post_trace eps={row['eps']}")
        require_cell_token(trow, 5, f"{row['min_D']:.6f}", f"T06 171.2 fourier min_D eps={row['eps']}")

    # T07: §2.3 Quartic-Jacobian cumulant peaks & lower enclosures
    c171 = p171["quartic_jacobian_and_cumulant_jump"]
    for peak, encl in zip(c171["interior_peaks"], c171["rigorous_lower_enclosures"]):
        a = peak["alpha"]
        trow = find_row(7, lambda r, k=f"`{fmt_alpha(a)}`": r[0] == k, f"T07 alpha={a}")
        require_cell_token(trow, 1, f"{peak['tau_peak']:.6f}", f"T07 171.3 tau_peak alpha={a}")
        require_cell_token(trow, 2, f"{peak['C_peak']:.6f}", f"T07 171.3 C_peak alpha={a}")
        require_cell_token(trow, 3, f"{encl['tau_cert']:.3f}", f"T07 171.3 tau_cert alpha={a}")
        require_cell_token(trow, 4, f"{encl['C_lower_bound']:.6f}", f"T07 171.3 C_lower alpha={a}")

    # T08: §2.4 Standing-wave c2 shift
    for row in p171["null_cone_nilpotent_and_standing_shift"]["standing_richardson_n128"]:
        a = row["alpha"]
        trow = find_row(8, lambda r, k=f"`{fmt_alpha(a)}`": r[0] == k, f"T08 alpha={a}")
        require_cell_token(trow, 1, f"{row['c2_exact']:.8f}", f"T08 171.4 c2_exact alpha={a}")
        require_cell_token(trow, 2, f"{row['c2_measured']:.8f}", f"T08 171.4 c2_meas alpha={a}")

    # T09: §3.1 Beltrami core ceiling
    p172 = data["package_172"]
    b172 = p172["beltrami_core_finite_alpha_saturation"]
    for row in b172["ceilings"]:
        a = row["alpha"]
        trow = find_row(9, lambda r, k=f"`{fmt_alpha(a)}`": r[0] == k, f"T09 alpha={a}")
        require_cell_token(trow, 1, f"{row['X_ceiling_exact']:.8f}", f"T09 172.1 ceiling alpha={a}")
    for row in b172["small_b_samples"]:
        if row["alpha"] > 0.0:
            a = row["alpha"]
            col_i = 2 if abs(row["b"] - 0.01) < 1e-12 else 3
            trow = find_row(9, lambda r, k=f"`{fmt_alpha(a)}`": r[0] == k, f"T09 x_star alpha={a}")
            require_cell_token(trow, col_i, f"{row['x_star']:.8f}", f"T09 172.1 x_star alpha={a} b={row['b']}")

    # T10: §3.2 Global Legendre clamp
    for row in p172["global_legendre_clamp_diffeomorphism"]["samples"]:
        a = row["alpha"]
        p = row["p"]
        trow = find_row(10, lambda r, ka=f"`{fmt_alpha(a)}`", kp=f"`{p}`": r[0] == ka and r[1] == kp, f"T10 a={a} p={p}")
        require_cell_token(trow, 2, f"{row['delta_defect']:.10f}", f"T10 172.2 delta a={a} p={p}")
        require_cell_token(trow, 3, f"{row['H_p']:.8f}", f"T10 172.2 H a={a} p={p}")
        require_cell_token(trow, 4, f"{row['rel_err_1term']:.6f}", f"T10 172.2 err1 a={a} p={p}")
        require_cell_token(trow, 5, f"{row['rel_err_2term']:.6f}", f"T10 172.2 err2 a={a} p={p}")
        require_cell_token(trow, 6, f"{row['rel_err_3term']:.6f}", f"T10 172.2 err3 a={a} p={p}")

    # T11: §3.3 Subcritical Wronskian gauge law
    g172 = p172["subcritical_gauge_reciprocity_and_comoving_rectification"]
    for row in g172["harmonic_layer_rows"]:
        w_tok = f"\\omega = {row['omega']}"
        s_tok = f"`{row['sigma']}`"
        trow = find_row(11, lambda r, wt=w_tok, st=s_tok: (wt in r[0] and r[1] == st), f"T11 w={row['omega']} s={row['sigma']}")
        require_cell_token(trow, 2, f"{row['T_plus_shoot']:.8f}", f"T11 172.3 T+ w={row['omega']} s={row['sigma']}")
        require_cell_token(trow, 3, f"{row['T_minus_shoot']:.8f}", f"T11 172.3 T- w={row['omega']} s={row['sigma']}")
        require_cell_token(trow, 4, f"{row['ratio_shoot']:.8f}", f"T11 172.3 ratio w={row['omega']} s={row['sigma']}")
    for row in g172["time_domain_pulse_n4800"]:
        if row["gamma"] > 0.0:
            s_tok = f"`{row['sigma']}`"
            trow = find_row(11, lambda r, st=s_tok: ("Time-domain" in r[0] and r[1] == st), f"T11 pulse s={row['sigma']}")
            col_i = 2 if row["direction"] in (1, "plus", "+1") else 3
            require_cell_token(trow, col_i, f"{row['transmitted']:.8f}", f"T11 172.3 pulse T s={row['sigma']} dir={row['direction']}")
            require_cell_token(trow, 4, f"{row['ratio_Tplus_over_Tminus']:.6f}", f"T11 172.3 pulse ratio s={row['sigma']}")

    # T12: §3.4 Radial winding BVP & cones (strict left-to-right order on multi-token cells)
    z172 = p172["zero_threshold_trace_and_radial_winding_metric"]
    for row in z172["radial_bvp_stages800"]:
        if abs(row["R"] - 35.0) < 1e-12:
            key = f"`({row['a']}, {row['alpha']})`"
            trow = find_row(12, lambda r, k=key: r[0] == k, f"T12 a={row['a']} alpha={row['alpha']}")
            require_cell_token(trow, 1, f"{row['core_slope_c']:.8f}", f"T12 172.4 c {key}")
            require_cell_token(trow, 2, f"{row['D0']:.8f}", f"T12 172.4 D0 {key}")
            require_cell_tokens_in_order(
                trow,
                3,
                [f"{row['outer_log_slope']:.6f}", f"{row['exact_log_slope_2pi_Fprime_b']:.6f}"],
                f"T12 172.4 outer log slope (num / exact) {key}",
            )
    for row in z172["principal_symbol_cones"]:
        key = f"`({row['a']}, {row['alpha']})`"
        trow = find_row(12, lambda r, k=key: r[0] == k, f"T12 cones {key}")
        require_cell_tokens_in_order(
            trow,
            4,
            [f"{cr:.6f}" for cr in row["center_radial_speeds"]],
            f"T12 172.4 c_r(0) pair {key}",
        )
        require_cell_token(trow, 5, "1.0", f"T12 172.4 c_z(0) {key}")
        require_cell_token(trow, 6, f"{row['axial_to_slow_ratio']:.6f}", f"T12 172.4 ratio {key}")
        require_cell_token(trow, 7, f"{row['wrong_sqrt_D0_proxy_ratio']:.6f}", f"T12 172.4 proxy {key}")

    # T13: §4.1 Floquet-steepening competition & free two-component evolution
    p173 = data["package_173"]
    f173 = p173["floquet_steepening_competition"]

    def b_to_t13_token(b_val):
        rb = round(b_val, 6)
        if rb == 0.333333:
            return "`1/3`"
        if rb == 0.833333:
            return "`5/6`"
        if rb == 0.9:
            return "`0.90`"
        if rb == 0.95:
            return "`0.95`"
        return None

    for row in f173["competition_table"]:
        btok = b_to_t13_token(row["b"])
        if btok is not None:
            atok = f"`{fmt_alpha(row['alpha'])}`"
            trow = find_row(13, lambda r, b_=btok, a_=atok: r[0] == b_ and r[1] == a_, f"T13 comp b={btok} a={atok}")
            require_cell_token(trow, 2, f"{row['Lambda']:.8f}", f"T13 173.1 Lambda b={btok} a={atok}")
            require_cell_token(trow, 3, f"{row['N_comp']:.6f}", f"T13 173.1 N_comp b={btok} a={atok}")
    for row in f173["free_two_component_long_n256_4096"]:
        btok = b_to_t13_token(row["b"])
        atok = f"`{fmt_alpha(row['alpha'])}`"
        trow = find_row(13, lambda r, b_=btok, a_=atok: r[0] == b_ and r[1] == a_, f"T13 free b={btok} a={atok}")
        require_cell_token(trow, 4, f"{row['amplification']:.6f}", f"T13 173.1 amp b={btok} a={atok}")
        require_cell_token(trow, 5, f"{row['w4_over_w2']:.6f}", f"T13 173.1 w4/w2 b={btok} a={atok}")
        require_cell_token(trow, 6, f"{row['w6_over_w2']:.6f}", f"T13 173.1 w6/w2 b={btok} a={atok}")
        require_cell_token(trow, 7, f"{row['H_error_to_slice']:.6e}", f"T13 173.1 H_err b={btok} a={atok}")

    # T14: §4.2 Constrained periodic-chain cumulants (strict left-to-right alpha & value order!)
    c173 = p173["constrained_lattice_cumulants"]
    alpha_order = (0.0, 0.003095, 0.1)
    alpha_order_tokens = [fmt_alpha(a) for a in alpha_order]

    t14_n2 = find_row(14, lambda r: "Planar" in r[0] and "N = 2" in r[0], "T14 Planar N=2")
    n2_by_a = {r["alpha"]: r for r in c173["marginal_N2_log_beta_1e_8"]}
    require_cell_tokens_in_order(t14_n2, 1, alpha_order_tokens, "T14 173.2 N=2 alpha order")
    require_cell_tokens_in_order(
        t14_n2,
        3,
        [f"{n2_by_a[a]['beta4_Z_over_8pi3']:.6f}" for a in alpha_order],
        "T14 173.2 N=2 measured values in alpha order",
    )

    t14_n3q = find_row(14, lambda r: "Planar" in r[0] and "N = 3" in r[0] and "quadrature" in r[0], "T14 Planar N=3 quad")
    t14_n3t = find_row(14, lambda r: "Planar" in r[0] and "N = 3" in r[0] and "turnover" in r[0], "T14 Planar N=3 turn")
    n3_tau5000 = {r["alpha"]: r for r in c173["planar_N3_quadrature_order80"] if r["tau"] == 5000.0}
    require_cell_tokens_in_order(t14_n3q, 1, alpha_order_tokens, "T14 173.2 N=3 quad alpha order")
    require_cell_tokens_in_order(
        t14_n3q,
        3,
        [f"{n3_tau5000[a]['c3']:.6f}" for a in alpha_order],
        "T14 173.2 N=3 tau=5000 values in alpha order",
    )
    require_cell_tokens_in_order(t14_n3q, 4, ["2.333333", "2.166667"], "T14 173.2 N=3 exact limits")

    n3_turn = {
        r["tau"]: r
        for r in c173["planar_N3_quadrature_order80"]
        if abs(r["alpha"] - 0.003095) < 1e-12 and r["tau"] in (3.0, 5.0)
    }
    require_cell_tokens_in_order(t14_n3t, 1, ["0.003095"], "T14 173.2 N=3 turnover alpha")
    require_cell_tokens_in_order(
        t14_n3t,
        3,
        [f"{n3_turn[3.0]['c3']:.6f}", f"{n3_turn[5.0]['c3']:.6f}"],
        "T14 173.2 N=3 turnover tau=3 vs tau=5 order",
    )

    metro_grouped = {}
    for row in c173["metropolis_chains_tau5000"]:
        metro_grouped.setdefault((row["geometry"], row["N"]), {})[row["alpha"]] = row
    expected_planar_limits = {6: ["2.666667", "2.333333"], 12: ["2.833333", "2.416667"]}
    for (geom, n_val), by_a in sorted(metro_grouped.items()):
        geom_kw = "Compact" if geom == "sphere" else "Planar"
        n_kw = f"N = {n_val}"
        trow = find_row(14, lambda r, g_=geom_kw, n_=n_kw: g_ in r[0] and n_ in r[0], f"T14 {geom_kw} {n_kw}")
        require_cell_tokens_in_order(trow, 1, alpha_order_tokens, f"T14 173.2 {geom_kw} {n_kw} alpha order")
        require_cell_tokens_in_order(
            trow,
            3,
            [f"{by_a[a]['c_mean']:.6f}" for a in alpha_order],
            f"T14 173.2 {geom_kw} {n_kw} c_mean values in alpha order",
        )
        if geom == "flat":
            require_cell_tokens_in_order(
                trow,
                4,
                expected_planar_limits[n_val],
                f"T14 173.2 {geom_kw} {n_kw} exact limits",
            )
        else:
            require_cell_tokens_in_order(trow, 4, ["2"], f"T14 173.2 {geom_kw} {n_kw} universal limit 2")

    # T15: §4.3 Global topological 3-parameter witness family
    for row in p173["global_topological_lower_bound"]["three_param_witness_n80"]:
        mtok = f"`{row['m']}`"
        atok = f"`{fmt_alpha(row['alpha'])}`"
        trow = find_row(15, lambda r, m_=mtok, a_=atok: r[0].startswith(m_) and r[1] == a_, f"T15 m={row['m']} a={row['alpha']}")
        require_cell_token(trow, 2, f"{row['lambda']:.6f}", f"T15 173.3 lam m={row['m']} a={row['alpha']}")
        require_cell_token(trow, 3, f"{row['E']:.6f}", f"T15 173.3 E m={row['m']} a={row['alpha']}")
        require_cell_token(trow, 4, f"{row['f_alphaD']:.6f}", f"T15 173.3 f m={row['m']} a={row['alpha']}")
        require_cell_token(trow, 5, f"{row['kappa']:.6f}", f"T15 173.3 kappa m={row['m']} a={row['alpha']}")
        require_cell_token(trow, 6, f"{row['E_over_AMGM']:.6f}", f"T15 173.3 ratio m={row['m']} a={row['alpha']}")

    # T16: §4.4 Characteristic null-coordinate scattering
    s173 = p173["characteristic_null_scattering"]
    for row in s173["scattering_n2048_equal_width"]:
        atok = f"`{fmt_alpha(row['alpha'])}`"
        amptok = f"`({row['A_R']}, {row['A_L']})`"
        etok = f"`{row['eta']}`"
        trow = find_row(16, lambda r, a_=atok, ap_=amptok, e_=etok: r[0] == a_ and r[1] == ap_ and r[2] == e_, f"T16 a={row['alpha']} A={amptok} eta={row['eta']}")
        require_cell_token(trow, 3, f"{row['delta_xR_over_HL']:.6f}", f"T16 173.4 dx/HL a={row['alpha']} eta={row['eta']}")
        require_cell_token(trow, 4, f"{row['delta_shape']:.6e}", f"T16 173.4 dshape a={row['alpha']} eta={row['eta']}")
        require_cell_token(trow, 5, f"{row['fifth_order_prediction']:.6e}", f"T16 173.4 pred a={row['alpha']} eta={row['eta']}")
        require_cell_token(trow, 6, f"{row['dER_over_ER']:.3e}", f"T16 173.4 dER a={row['alpha']} eta={row['eta']}")

    pw = s173["parity_exponents_n2048"]
    for tok, lbl in (
        (f"p_alpha = {pw['p_alpha']:.6f}", "173.4 p_alpha"),
        (f"q_even = {pw['q_even']:.6f}", "173.4 q_even"),
        (f"q_asym = {pw['q_asym']:.6f}", "173.4 q_asym"),
        (f"{pw['coeff_rel_err_A0p10']:.6f}", "173.4 coeff_err_A0p10"),
        (f"{pw['coeff_rel_err_A0p15']:.6f}", "173.4 coeff_err_A0p15"),
    ):
        require(f"`{tok}`" in doc_text, f"BLIND_09 missing prose token `{tok}` ({lbl})")


def verify_sterile_protocols(repo_root):
    forbidden_cosmo_toe_re = re.compile(
        r"(?:dark\s+matter|dark\s+energy|big\s+bang|cosmolog|black\s+hole|graviton|pre-?geometric|"
        r"theory\s+of\s+everything|\bToE\b|\bSPARC\b|\bMOND\b|\bDESI\b|Pantheon|BepiColombo|Cassini|"
        r"\bMercury\b|\bproton\b|\bneutron\b|\bdeuteron\b|\bneutrino\b|\bCMB\b|\bBBN\b|Planck\s+scale)",
        re.IGNORECASE,
    )
    for rel_path in PROTOCOL_FILES:
        path = repo_root / rel_path
        require(path.is_file() and path.stat().st_size > 0, f"Missing or empty sterile protocol: {rel_path}")
        text = path.read_text(encoding="utf-8")
        match = forbidden_cosmo_toe_re.search(text)
        require(match is None, f"Out-of-scope cosmology/ToE term in sterile protocol {rel_path}: {match.group(0) if match else ''}")


def verify_repo_hygiene(repo_root):
    required_files = ("README.md", "CONTRIBUTING.md", "CREDITS.md", "CITATION.cff", "LICENSE", "predictions/README.md")
    for name in required_files:
        path = repo_root / name
        require(path.is_file() and path.stat().st_size > 0, f"Missing or empty required file: {name}")

    readme_text = (repo_root / "README.md").read_text(encoding="utf-8")
    credits_text = (repo_root / "CREDITS.md").read_text(encoding="utf-8")
    citation_text = (repo_root / "CITATION.cff").read_text(encoding="utf-8")
    pred_readme_text = (repo_root / "predictions/README.md").read_text(encoding="utf-8")

    require((repo_root / "docs/README.md").is_file(), "Missing doc: docs/README.md")
    guide = {name: (repo_root / name).read_text(encoding="utf-8") for name in GUIDE_DOCS}
    index_text = guide["archive/v4/V4_INDEX.md"]
    for entry in ("lab/README.md", "guide/README.md", "guide/experiments.md", "guide/equation.md", "v5/BLIND/README.md",
                  "guide/verify.md", "guide/map.md", "guide/ai.md", "guide/flight.svg", "archive/v4/V4_INDEX.md"):
        require("](" + entry + ")" in readme_text or "](" + entry + "#" in readme_text,
                f"README.md missing route {entry}")
    for doi in ("10.5281/zenodo.25825886", "10.5281/zenodo.25807327", "10.5281/zenodo.25755031", "10.5281/zenodo.25755030"):
        require(doi in readme_text, f"README.md missing edition DOI {doi}")
    require('\nversion: "5.5.0"\n' in citation_text and '\ndate-released: 2027-01-02\n' in citation_text and '/releases/tag/v5.5.0"' in citation_text and not re.search(r"(?m)^doi:",citation_text), "Check the GitHub version, release date and tag in CITATION.cff")
    require("10.5281/zenodo.25755031" in citation_text, "Missing fifth edition citation")
    require("cef9167c" not in index_text, "Stale pre-GO Paper XLVIII hash in the historical index")
    # Concept DOIs & Paper XL..XLVIII / Frozen Prediction DOI check
    for doi in CONCEPT_DOIS:
        require(doi in index_text, f"archive/v4/V4_INDEX.md missing Concept DOI {doi}")
    for live_doi, label in (
        ("10.5281/zenodo.24867801", "Paper XL"),
        ("10.5281/zenodo.24872398", "Paper XLI"),
        ("10.5281/zenodo.24889253", "Paper XLII"),
        ("10.5281/zenodo.24906868", "Paper XLIII"),
        ("10.5281/zenodo.24918345", "Frozen Prediction"),
        ("10.5281/zenodo.24933358", "Paper XLIV"),
        ("10.5281/zenodo.24945848", "Mercury 1PN Capsule v1.1"),
        ("10.5281/zenodo.24968799", "Paper XLV"),
        ("10.5281/zenodo.24976562", "Paper XLVI"),
        ("10.5281/zenodo.25003312", "Paper XLVII"),
        ("10.5281/zenodo.25003685", "Paper XLVIII"),
    ):
        require(live_doi in index_text, f"archive/v4/V4_INDEX.md missing {label} DOI {live_doi}")
        require(live_doi in citation_text, f"CITATION.cff missing {label} DOI {live_doi}")
    for concept_doi, label in (
        ("10.5281/zenodo.25003311", "Paper XLVII Concept"),
        ("10.5281/zenodo.25003684", "Paper XLVIII Concept"),
    ):
        require(concept_doi in index_text, f"archive/v4/V4_INDEX.md missing {label} DOI {concept_doi}")
    require("cef9167c" not in readme_text, "README.md still contains stale pre-GO Paper XLVIII hash cef9167c")
    require("cef9167c" not in citation_text, "CITATION.cff still contains stale pre-GO Paper XLVIII hash cef9167c")
    require("10.5281/zenodo.24933358" in credits_text, "CREDITS.md missing Paper XLIV DOI")
    require("10.5281/zenodo.24793340" in citation_text, "CITATION.cff missing primary Concept DOI")
    require("10.5281/zenodo.24793340" in credits_text, "CREDITS.md missing primary Concept DOI")
    require("0009-0006-5973-0085" in readme_text and "0009-0006-5973-0085" in citation_text, "ORCID missing")
    require(GITHUB_URL in readme_text, f"README.md missing GitHub URL {GITHUB_URL}")
    require(ZENODO_ORCID_URL in readme_text, f"README.md missing Zenodo ORCID URL {ZENODO_ORCID_URL}")
    require(GITHUB_URL in citation_text, f"CITATION.cff missing GitHub URL {GITHUB_URL}")
    require(GITHUB_URL in credits_text and ZENODO_ORCID_URL in credits_text, "CREDITS.md missing bidirectional URLs")
    require("General Relativity Docking Scoreboard" in index_text, "archive/v4/V4_INDEX.md missing General Relativity Docking Scoreboard")

    markdown = {
        **guide,
        "README.md": readme_text,
        "AGENTS.md": (repo_root / "AGENTS.md").read_text(encoding="utf-8"),
        "CONTRIBUTING.md": (repo_root / "CONTRIBUTING.md").read_text(encoding="utf-8"),
        "CREDITS.md": credits_text,
        "archive/v4/V4_0_RELEASE_READINESS_FOR_AUDIT.md": (repo_root / "archive/v4/V4_0_RELEASE_READINESS_FOR_AUDIT.md").read_text(encoding="utf-8"),
        "archive/v4/BLIND_AUTONOMY_AUDIT_v4_0.md": (repo_root / "archive/v4/BLIND_AUTONOMY_AUDIT_v4_0.md").read_text(encoding="utf-8"),
        "predictions/README.md": pred_readme_text,
    }
    for doc_name in EXPECTED_DOCS:
        relative_path = f"docs/{doc_name}"
        doc_path = repo_root / relative_path
        require(doc_path.is_file() and doc_path.stat().st_size > 0, f"Missing doc: {relative_path}")
        doc_text = doc_path.read_text(encoding="utf-8")
        require(GITHUB_URL in doc_text, f"{relative_path} missing GitHub URL {GITHUB_URL}")
        require(ZENODO_ORCID_URL in doc_text, f"{relative_path} missing Zenodo ORCID URL {ZENODO_ORCID_URL}")
        markdown[relative_path] = doc_text
    for proto_path in PROTOCOL_FILES:
        p = repo_root / proto_path
        require(p.is_file() and p.stat().st_size > 0, f"Missing protocol: {proto_path}")
        markdown[proto_path] = p.read_text(encoding="utf-8")

    # Complete local file link AND intra-file / cross-file GitHub-slug #anchor validator
    verify_markdown_anchors(repo_root, markdown)

    # Verify Hero Preview PNG (2560x1280)
    hero_png = repo_root / HERO
    require(hero_png.is_file() and hero_png.stat().st_size > 10000, "Missing or empty assets/hero_preview_determinantal_s2.png")
    hdr = hero_png.read_bytes()[:24]
    require(hdr[:8] == b"\x89PNG\r\n\x1a\n", "Hero preview is not a valid PNG")
    w_px = int.from_bytes(hdr[16:20], "big")
    h_px = int.from_bytes(hdr[20:24], "big")
    require((w_px, h_px) == (2560, 1280), f"Hero preview dimensions {(w_px, h_px)} != (2560, 1280)")
    require("assets/hero_preview_determinantal_s2.png" in index_text, "archive/v4/V4_INDEX.md missing hero preview embed")
    require("10.5281/zenodo.25161580" in index_text, "archive/v4/V4_INDEX.md missing S2 Pattern Language Version DOI")
    require("10.5281/zenodo.25161579" in index_text, "archive/v4/V4_INDEX.md missing S2 Pattern Language Concept DOI")
    require("Talk With Your Own AI" in index_text, "archive/v4/V4_INDEX.md missing AI exploration guide section")
    require("12-Sector Internal Audit Scoreboard" in index_text, "archive/v4/V4_INDEX.md missing 12-Sector Internal Audit Scoreboard")
    for sector_idx in range(1, 13):
        require(f"| {sector_idx} |" in index_text, f"archive/v4/V4_INDEX.md missing audit sector row {sector_idx}")
    verbatim_math_re = re.compile(r"\$`([^`\n]+?)`\$")
    bare_math_re = re.compile(r"(?<!\\)\$(?!\$)([^$\n]+?)(?<!\\)\$")
    hyphen_math_re = re.compile(r"[A-Za-z0-9-]-\$")
    italic_math_re = re.compile(r"(?<!\*)\*\$|\$\*(?!\*)")
    unescaped_delim_re = re.compile(r"\\(?:bigl|Bigl|biggl|Biggl|bigr|Bigr|biggr|Biggr|left|right)\s*[{}]")
    double_underscore_re = re.compile(r"[A-Za-z]__")

    forbidden_nicknames_re = re.compile(
        r"(?:\u0420\u0430\u0437\u0432\u0435\u0434\u0447\u0438\u043a|\u0421\u0442\u0443\u0434\u0435\u043d\u0442|\u0410\u0441\u043f\u0438\u0440\u0430\u043d\u0442|\u0422\u0440\u0435\u0442\u0438\u0439|Experimenter\s*3|s2-aspirant)",
        re.IGNORECASE,
    )


    require(
        "BLIND_09_UNIQUE_L_ALPHA_STRUCTURAL_LAWS.md" in markdown["docs/BLIND_00_DETERMINANTAL_S2_MODEL.md"],
        "BLIND_00 missing navigation index entry for BLIND_09_UNIQUE_L_ALPHA_STRUCTURAL_LAWS.md",
    )
    require(
        "BLIND_09_UNIQUE_L_ALPHA_STRUCTURAL_LAWS.md" in markdown["docs/00_HOW_TO_DISCUSS_WITH_AI.md"],
        "00_HOW_TO_DISCUSS_WITH_AI.md missing navigation entry for BLIND_09_UNIQUE_L_ALPHA_STRUCTURAL_LAWS.md",
    )

    audited_md = {
        **guide,
        "README.md": readme_text,
        "archive/v4/V4_0_RELEASE_READINESS_FOR_AUDIT.md": markdown["archive/v4/V4_0_RELEASE_READINESS_FOR_AUDIT.md"],
        "archive/v4/BLIND_AUTONOMY_AUDIT_v4_0.md": markdown["archive/v4/BLIND_AUTONOMY_AUDIT_v4_0.md"],
        "predictions/README.md": pred_readme_text,
        **{f"docs/{name}": markdown[f"docs/{name}"] for name in EXPECTED_DOCS},
        **{proto_path: markdown[proto_path] for proto_path in PROTOCOL_FILES},
    }
    for rel_path, md_text in audited_md.items():
        require(r"\operatorname" not in md_text, f"{rel_path}: forbidden \\operatorname macro")
        require(unescaped_delim_re.search(md_text) is None, f"{rel_path}: unescaped brace after delimiter sizing macro")
        require("$0" not in md_text, f"{rel_path}: unescaped $0 currency string")
        require(private_word(md_text) is None, f"{rel_path}: private label")
        require(forbidden_nicknames_re.search(md_text) is None, f"{rel_path}: forbidden internal colleague nickname")
        require(not private_reference(md_text), f"{rel_path}: private source reference")
        in_code = False
        in_math_fence = False
        for lineno, raw_line in enumerate(md_text.splitlines(), 1):
            stripped = raw_line.strip()
            if stripped.startswith("```"):
                if not in_code:
                    in_code = True
                    in_math_fence = stripped.startswith("```math")
                else:
                    in_code = False
                    in_math_fence = False
                continue
            if in_code:
                if in_math_fence:
                    require(double_underscore_re.search(raw_line) is None, f"{rel_path}: double underscore in math block at line {lineno}")
                continue
            require("$$" not in raw_line, f"{rel_path}: bare $$ display math at line {lineno} (use ```math fenced block)")
            require(hyphen_math_re.search(raw_line) is None, f"{rel_path}: hyphen-attached math prefix at line {lineno}")
            require(italic_math_re.search(raw_line) is None, f"{rel_path}: italic-math *$ or $* collision at line {lineno}")
            for m in verbatim_math_re.finditer(raw_line):
                require(double_underscore_re.search(m.group(1)) is None, f"{rel_path}: double underscore in inline math at line {lineno}")
            if stripped.startswith("|") and stripped.endswith("|"):
                for m in verbatim_math_re.finditer(raw_line):
                    require("|" not in m.group(1), f"{rel_path} raw pipe in table math at line {lineno}: {m.group(0)}")
                no_verbatim = verbatim_math_re.sub("", raw_line)
                for m in bare_math_re.finditer(no_verbatim):
                    require("|" not in m.group(1), f"{rel_path} raw pipe in table math at line {lineno}: {m.group(0)}")

    for data_name in DATA_FILES:
        data_txt = (repo_root / "data" / data_name).read_text(encoding="utf-8")
        require(private_word(data_txt) is None, f"data/{data_name}: private label")
        require(forbidden_nicknames_re.search(data_txt) is None, f"data/{data_name}: forbidden internal colleague nickname")

    # Check for zero AppleDouble ._* files anywhere in repo_root
    apple_double = [str(p.relative_to(repo_root)) for p in repo_root.rglob("._*")]
    require(len(apple_double) == 0, f"AppleDouble ._* files found: {apple_double}")

    # Scan release text files, excluding Git metadata and local environment files.
    text_suffixes = {".md", ".json", ".cff", ".py", ".txt", ".yml", ""}
    scanned = 0
    for name in RELEASE_FILES:
        path = repo_root / name
        if path.suffix.lower() not in text_suffixes:
            continue
        content = path.read_text(encoding="utf-8")
        if name.startswith("v5/") and path.suffix==".md":
            require(private_word(content) is None and not private_reference(content) and not forbidden_nicknames_re.search(content), name)
        match = EMAIL_RE.search(content)
        require(match is None, f"Email address found in {path.relative_to(repo_root)}: {match.group(0) if match else ''}")
        scanned += 1

    return len(EXPECTED_DOCS) + len(PROTOCOL_FILES), scanned


def verify_manifest(repo_root, manifest_name="SHA256SUMS", expected_files=RELEASE_FILES):
    manifest = repo_root / manifest_name
    require(manifest.is_file(), f"Missing checksum manifest: {manifest_name}")
    expected_set = set(expected_files)
    seen = set()
    for line in manifest.read_text(encoding="utf-8").splitlines():
        match = re.fullmatch(r"([0-9a-f]{64})  (\S+)", line)
        require(match is not None, f"Malformed checksum entry: {line!r}")
        digest, name = match.groups()
        require(name in expected_set and name not in seen, f"Unexpected or duplicate checksum entry: {name}")
        path = repo_root / name
        require(path.is_file() and not path.is_symlink(), f"Missing or nonregular release file: {name}")
        require(hashlib.sha256(path.read_bytes()).hexdigest() == digest, f"SHA-256 mismatch: {name}")
        seen.add(name)
    require(seen == expected_set, f"Checksum manifest {manifest_name} does not cover the full file set")

    # Strict untracked-file rejection (ignoring only .git/, __pycache__/, and the manifest file itself)
    actual_files = set()
    for p in repo_root.rglob("*"):
        if p.is_dir() and not p.is_symlink():
            continue
        rel_parts = p.relative_to(repo_root).parts
        if ".git" in rel_parts or "__pycache__" in rel_parts:
            continue
        rel_posix = "/".join(rel_parts)
        if rel_posix == manifest_name:
            continue
        actual_files.add(rel_posix)
    extra = sorted(actual_files - expected_set)
    require(len(extra) == 0, f"Unexpected untracked file(s) outside {manifest_name}: {extra}")


def verify_standalone_data_zip(repo_root):
    """Verify unpacked standalone DETERMINANTAL_S2_DATA_AND_VERIFIER_v4.zip archive."""
    audit_zero_asserts(repo_root / "verify_all.py")
    apple_double = [str(p.relative_to(repo_root)) for p in repo_root.rglob("._*")]
    require(len(apple_double) == 0, f"AppleDouble ._* files found: {apple_double}")

    require("LICENSE" in DATA_ZIP_FILES, "LICENSE must be included in DATA_ZIP_FILES")
    require(
        not (repo_root / "CITATION.cff").exists(),
        "Mutable staging CITATION.cff must not be bundled inside immutable DETERMINANTAL_S2_DATA_AND_VERIFIER_v4.zip",
    )
    for req_file in ("LICENSE", "CREDITS.md", "predictions/README.md"):
        p = repo_root / req_file
        require(p.is_file() and p.stat().st_size > 0, f"Missing required standalone archive file: {req_file}")
    require("MIT License" in (repo_root / "LICENSE").read_text(encoding="utf-8"), "LICENSE missing MIT License text")

    pred_md = {"predictions/README.md": (repo_root / "predictions/README.md").read_text(encoding="utf-8")}
    verify_markdown_anchors(repo_root, pred_md)


    forbidden_nicknames_re = re.compile(
        r"(?:\u0420\u0430\u0437\u0432\u0435\u0434\u0447\u0438\u043a|\u0421\u0442\u0443\u0434\u0435\u043d\u0442|\u0410\u0441\u043f\u0438\u0440\u0430\u043d\u0442|\u0422\u0440\u0435\u0442\u0438\u0439|Experimenter\s*3|s2-aspirant)",
        re.IGNORECASE,
    )
    pending_re = re.compile(r"\[PENDING")
    for rel_name in ("LICENSE", "CREDITS.md", "predictions/README.md", *(f"data/{n}" for n in DATA_FILES)):
        txt = (repo_root / rel_name).read_text(encoding="utf-8")
        require(private_word(txt) is None, f"{rel_name}: private label")
        require(forbidden_nicknames_re.search(txt) is None, f"{rel_name}: forbidden internal colleague nickname")
        require(pending_re.search(txt) is None, f"{rel_name}: staging PENDING placeholder inside immutable data archive")

    text_suffixes = {".md", ".json", ".cff", ".py", ".txt", ".yml", ""}
    scanned = 0
    for name in DATA_ZIP_FILES:
        path = repo_root / name
        require(path.is_file(), f"Missing standalone archive file: {name}")
        if path.suffix.lower() in text_suffixes:
            content = path.read_text(encoding="utf-8")
            match = EMAIL_RE.search(content)
            require(match is None, f"Email address found in {name}: {match.group(0) if match else ''}")
            scanned += 1

    data_dir = repo_root / "data"
    verify_sheet_dataset(data_dir)
    verify_one_eighteenth_dataset(data_dir)
    verify_milne_dataset(data_dir)
    verify_trapped_cones_dataset(data_dir)
    verify_unified_v3_dataset(data_dir)
    verify_blind_09_dataset(data_dir)
    verify_manifest(repo_root, manifest_name="MANIFEST_DATA_ZIP.sha256", expected_files=DATA_ZIP_FILES)
    return len(DATA_ZIP_FILES), scanned


def run_all_checks(repo_root):
    audit_zero_asserts(repo_root / "verify_all.py")
    docs_checked, files_scanned = verify_repo_hygiene(repo_root)
    verify_sterile_protocols(repo_root)
    data_dir = repo_root / "data"
    verify_sheet_dataset(data_dir)
    verify_one_eighteenth_dataset(data_dir)
    verify_milne_dataset(data_dir)
    verify_trapped_cones_dataset(data_dir)
    verify_unified_v3_dataset(data_dir)
    b09_data = verify_blind_09_dataset(data_dir)
    verify_blind_09_doc_binding(repo_root, b09_data)
    verify_manifest(repo_root, manifest_name="SHA256SUMS", expected_files=RELEASE_FILES)
    return docs_checked, files_scanned


def mutate_json(path, transform):
    data = json.loads(path.read_text(encoding="utf-8"))
    transform(data)
    path.write_text(json.dumps(data, indent=2), encoding="utf-8")


def halve_crossing_delays(data):
    for run in data["barbashov_chernikov_crossing_delay_alpha0"]["runs"]:
        run["exact_delay"] *= 0.5
        run["measured_delay"] *= 0.5


def recompute_manifest_file(root, manifest_name, file_list):
    lines = []
    for rel in sorted(file_list):
        digest = hashlib.sha256((root / rel).read_bytes()).hexdigest()
        lines.append(f"{digest}  {rel}")
    (root / manifest_name).write_text("\n".join(lines) + "\n", encoding="utf-8")


def swap_blind09_rows_and_reseal(replica):
    p = replica / "docs/BLIND_09_UNIQUE_L_ALPHA_STRUCTURAL_LAWS.md"
    txt = p.read_text(encoding="utf-8")
    require("`3.368963`" in txt and "`11.366605`" in txt, "Expected §4.1 tokens missing before row-swap probe")
    # Swap 3.368963 and 11.366605 ONLY inside the §4.1 Markdown table rows for b=0.90 and b=0.95
    lines = txt.splitlines()
    swapped = 0
    for idx, ln in enumerate(lines):
        if ln.startswith("| `0.90` | `0.003095` |"):
            lines[idx] = ln.replace("`3.368963`", "`11.366605`", 1)
            swapped += 1
        elif ln.startswith("| `0.95` | `0.003095` |"):
            lines[idx] = ln.replace("`11.366605`", "`3.368963`", 1)
            swapped += 1
    require(swapped == 2, f"Row-swap probe expected 2 table rows, mutated {swapped}")
    p.write_text("\n".join(lines) + "\n", encoding="utf-8")
    recompute_manifest_file(replica, "SHA256SUMS", RELEASE_FILES)


def corrupt_blind09_doi_and_reseal(replica):
    p = replica / "docs/BLIND_09_UNIQUE_L_ALPHA_STRUCTURAL_LAWS.md"
    txt = p.read_text(encoding="utf-8")
    txt = re.sub(
        r"^(\*\*Concept DOI:\*\*\s*).+$",
        r"\1`TBD-BROKEN-DOI`",
        txt,
        count=1,
        flags=re.MULTILINE,
    )
    p.write_text(txt, encoding="utf-8")
    recompute_manifest_file(replica, "SHA256SUMS", RELEASE_FILES)


def swap_blind09_c6_cell_order_and_reseal(replica):
    p = replica / "docs/BLIND_09_UNIQUE_L_ALPHA_STRUCTURAL_LAWS.md"
    txt = p.read_text(encoding="utf-8")
    old = "`2.654535`, `2.350631`, `2.328024`"
    new = "`2.654535`, `2.328024`, `2.350631`"
    require(old in txt, "Expected T14 c_6 ordered cell tokens missing before cell-order swap probe")
    p.write_text(txt.replace(old, new, 1), encoding="utf-8")
    recompute_manifest_file(replica, "SHA256SUMS", RELEASE_FILES)


def tamper_blind09_header_slice_and_reseal(replica):
    p = replica / "docs/BLIND_09_UNIQUE_L_ALPHA_STRUCTURAL_LAWS.md"
    txt = p.read_text(encoding="utf-8")
    old = "Free gain ($`t/t_b = 0.7421875`$)"
    new = "Free gain ($`t/t_b = 0.17421875`$)"
    require(old in txt, "Expected T13 amplification header missing before header-tamper probe")
    p.write_text(txt.replace(old, new, 1), encoding="utf-8")
    recompute_manifest_file(replica, "SHA256SUMS", RELEASE_FILES)


def partial_blind09_doi_mismatch_and_reseal(replica):
    minted = "10.5281/zenodo.25009999"
    p = replica / "docs/BLIND_09_UNIQUE_L_ALPHA_STRUCTURAL_LAWS.md"
    txt = p.read_text(encoding="utf-8")
    if "[PENDING ZENODO CONCEPT DOI — BLIND_09]" in txt:
        txt = txt.replace("[PENDING ZENODO CONCEPT DOI — BLIND_09]", minted)
        txt = txt.replace("[PENDING CERN ZENODO DOI MINTING — `BLIND_09`]", f"MINTED LIVE — `{minted}`")
    else:
        txt, n_sub = re.subn(
            r"^(\*\*Concept DOI:\*\*\s*).+$",
            rf"\1`{minted}`",
            txt,
            count=1,
            flags=re.MULTILINE,
        )
        require(n_sub == 1, "Expected Concept DOI line in BLIND_09 before partial mismatch probe")
    p.write_text(txt, encoding="utf-8")
    recompute_manifest_file(replica, "SHA256SUMS", RELEASE_FILES)


def break_readme_anchor_and_reseal(replica):
    p = replica / "README.md"
    txt = p.read_text(encoding="utf-8").replace("#1-scientific-overview", "#1-nonexistent-anchor", 1)
    p.write_text(txt, encoding="utf-8")
    recompute_manifest_file(replica, "SHA256SUMS", RELEASE_FILES)


def run_release_transition_positive_probe(repo_root):
    """Positive self-test: minting a live BLIND_09 Zenodo DOI cleanly across all 4 files and bumping CITATION.cff version must PASS."""
    minted_b09 = "10.5281/zenodo.25009999"
    minted_v4 = "10.5281/zenodo.25009998"
    with tempfile.TemporaryDirectory(prefix="det_s2_release_transition_") as tmp:
        replica = pathlib.Path(tmp)
        for relative_path in (*RELEASE_FILES, "SHA256SUMS"):
            destination = replica / relative_path
            destination.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(repo_root / relative_path, destination)
        for rel in (
            "docs/BLIND_09_UNIQUE_L_ALPHA_STRUCTURAL_LAWS.md",
            "docs/BLIND_00_DETERMINANTAL_S2_MODEL.md",
            "docs/00_HOW_TO_DISCUSS_WITH_AI.md",
            "archive/v4/V4_INDEX.md",
            "CITATION.cff",
        ):
            fp = replica / rel
            txt = fp.read_text(encoding="utf-8")
            txt = txt.replace("[PENDING ZENODO CONCEPT DOI — BLIND_09]", minted_b09)
            txt = txt.replace("[PENDING CERN ZENODO DOI MINTING — `BLIND_09`]", f"MINTED LIVE — `{minted_b09}`")
            txt = txt.replace("[PENDING ZENODO DOI — BLIND_09 Concept & v4.0 Version DOIs]", minted_b09)
            txt = txt.replace("[PENDING ZENODO DOI — BLIND_09]", minted_b09)
            txt = txt.replace("[PENDING ZENODO DOI]", minted_v4)
            if rel == "CITATION.cff":
                txt = txt.replace('version: "4.0.0-staging"', 'version: "4.0.0"', 1)
            fp.write_text(txt, encoding="utf-8")
        recompute_manifest_file(replica, "SHA256SUMS", RELEASE_FILES)
        run_all_checks(replica)
        print(f"POSITIVE TRANSITION PROBE [release_doi_transition_positive]: PASSED with simulated DOI {minted_b09}")


def run_tamper_self_tests(repo_root):
    sheet, stored, milne, trapped, unified_v3, blind_09 = (f"data/{name}" for name in DATA_FILES)
    fake_email = "fake.user" + chr(64) + "example.org"
    probes = (
        ("crossed_wave_null", "crossed-wave null p0",
         lambda d: mutate_json(d / trapped, lambda x: x["crossed_wave_quadratic_null"].__setitem__("p0", 1.56))),
        ("email_injection", "Email address found",
         lambda d: (d / "CREDITS.md").write_text((d / "CREDITS.md").read_text() + "\n" + fake_email)),
        ("concept_doi", "missing Concept DOI",
         lambda d: (d / "archive/v4/V4_INDEX.md").write_text((d / "archive/v4/V4_INDEX.md").read_text().replace("24793340", "99999999"))),
        ("virial_ceiling", "GL(3) upper bound",
         lambda d: mutate_json(d / stored, lambda x: x["corotating_gl3_tensor_virial_fa32127d1"].__setitem__("exact_upper_bound", 0.35))),
        ("missing_docs", "Missing doc:",
         lambda d: shutil.rmtree(d / "docs")),
        ("missing_figure", "missing local link",
         lambda d: (d / FIGURES[0]).unlink()),
        ("empty_impedance", "impedance grid is incomplete",
         lambda d: mutate_json(d / sheet, lambda x: x["exact_impedance_alpha0"].clear())),
        ("changed_sparc", "SPARC 123 total sqrt median",
         lambda d: mutate_json(d / sheet, lambda x: x["sparc_blind_5fold_cv_fa32127d1"]["cohorts"]["123"]["total"].__setitem__("M_bar_sqrt", 0.01))),
        ("rescaled_delays", "crossing delay from profile",
         lambda d: mutate_json(d / milne, halve_crossing_delays)),
        ("v3_pregeom_ppn_gamma", "eps_eta=0 D0s/D2 = -1/2",
         lambda d: mutate_json(d / unified_v3, lambda x: x["pregeometric_emergent_metric"]["epsilon_eta_0_pregeometric_tdiff"]["samples"][0].__setitem__("transverse_residue_ratio_D0s_over_D2", -0.25))),
        ("v3_electron_g2", "recorded g_exact = 2.0000000",
         lambda d: mutate_json(d / unified_v3, lambda x: x["helical_electron_ring_and_drift"]["exact_g2_virial_point"].__setitem__("g_exact", 1.5))),
        ("v3_sargent_fermi", "closed-form 3-body Fermi integral",
         lambda d: mutate_json(d / unified_v3, lambda x: x["proton_neutron_and_3d_deuteron"]["neutron_3body_sargent_fermi_lifetime"].__setitem__("f_Fermi_bare", 2.5))),
        ("v3_deuteron_quadrupole", "deuteron quadrupole moment Q_d must be strictly positive",
         lambda d: mutate_json(d / unified_v3, lambda x: x["proton_neutron_and_3d_deuteron"]["deuteron_3D_two_center_and_coupled_SD"]["coupled_3S1_3D1_observables"].__setitem__("Q_d_fm2", -0.1))),
        ("v4_blind09_beltrami_ceiling", "172.1 Beltrami ceiling cubic",
         lambda d: mutate_json(d / blind_09, lambda x: x["package_172"]["beltrami_core_finite_alpha_saturation"]["ceilings"][1].__setitem__("X_ceiling_exact", 49.0))),
        ("v4_blind09_cumulant_enclosure", "171.3 alpha=0.003095 lower enclosure must exceed 2.90",
         lambda d: mutate_json(d / blind_09, lambda x: x["package_171"]["quartic_jacobian_and_cumulant_jump"]["rigorous_lower_enclosures"][0].__setitem__("C_lower_bound", 2.85))),
        ("v4_blind09_wronskian_ratio", "172.3 R_exact = exp(2*int gamma*A*v_s/C)",
         lambda d: mutate_json(d / blind_09, lambda x: x["package_172"]["subcritical_gauge_reciprocity_and_comoving_rectification"].__setitem__("R_exact_comoving", 100.0))),
        ("v4_blind09_floquet_slope", "170.3 exact Floquet slope",
         lambda d: mutate_json(d / blind_09, lambda x: x["package_170"]["twospeed_dispersion_and_prescribed_floquet"].__setitem__("exact_floquet_limit_slope_b1third_a0p003095", 0.02))),
        ("v4_blind09_table_cell", "BLIND_09 table cell mismatch",
         lambda d: (d / "docs/BLIND_09_UNIQUE_L_ALPHA_STRUCTURAL_LAWS.md").write_text((d / "docs/BLIND_09_UNIQUE_L_ALPHA_STRUCTURAL_LAWS.md").read_text(encoding="utf-8").replace("48.42880243", "48.99999999"), encoding="utf-8")),
        ("v4_blind09_row_swap", "BLIND_09 table cell mismatch", swap_blind09_rows_and_reseal),
        ("v4_blind09_cell_order_swap", "BLIND_09 ordered cell token mismatch", swap_blind09_c6_cell_order_and_reseal),
        ("v4_blind09_header_tamper", "BLIND_09 table header mismatch", tamper_blind09_header_slice_and_reseal),
        ("v4_blind09_bad_doi", "BLIND_09 Concept DOI invalid", corrupt_blind09_doi_and_reseal),
        ("v4_doi_partial_mismatch", "Cross-file DOI mismatch", partial_blind09_doi_mismatch_and_reseal),
        ("v4_pkg173_lambda_formula", "173.1 exact Lambda",
         lambda d: mutate_json(d / blind_09, lambda x: x["package_173"]["floquet_steepening_competition"]["competition_table"][0].__setitem__("Lambda", 0.01))),
        ("v4_pkg173_chain_compact_limit", "173.2 compact S^2 chain must approach 2.0",
         lambda d: mutate_json(d / blind_09, lambda x: x["package_173"]["constrained_lattice_cumulants"]["metropolis_chains_tau5000"][3].__setitem__("c_mean", 2.5))),
        ("v4_pkg173_topo_amgm_bound", "173.3 E/AM-GM lower bound violated",
         lambda d: mutate_json(d / blind_09, lambda x: x["package_173"]["global_topological_lower_bound"]["three_param_witness_n80"][0].__setitem__("E_over_AMGM", 0.95))),
        ("v4_pkg173_null_scatter_parity", "173.4 even parity exponent q_even ~ 6",
         lambda d: mutate_json(d / blind_09, lambda x: x["package_173"]["characteristic_null_scattering"]["parity_exponents_n2048"].__setitem__("q_even", 4.0))),
        ("v4_protocol_cosmology_leak", "Out-of-scope cosmology/ToE term in sterile protocol",
         lambda d: (d / "docs/protocols/LAB_01_NBN_THZ_HIGGS.md").write_text((d / "docs/protocols/LAB_01_NBN_THZ_HIGGS.md").read_text(encoding="utf-8") + "\nTest dark matter leak.\n", encoding="utf-8")),
        ("broken_markdown_anchor", "broken Markdown anchor #1-nonexistent-anchor", break_readme_anchor_and_reseal),
        ("extra_untracked_file", "Unexpected untracked file(s) outside SHA256SUMS",
         lambda d: (d / "stray_untracked_probe.txt").write_text("untracked\n", encoding="utf-8")),
        ("changed_readme_number", "SHA-256 mismatch: README.md",
         lambda d: (d / "README.md").write_text((d / "README.md").read_text().replace("78%", "98%"))),
    )
    for name, reason, mutate in probes:
        with tempfile.TemporaryDirectory(prefix="det_s2_tamper_") as tmp:
            replica = pathlib.Path(tmp)
            for relative_path in (*RELEASE_FILES, "SHA256SUMS"):
                destination = replica / relative_path
                destination.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(repo_root / relative_path, destination)
            mutate(replica)
            try:
                run_all_checks(replica)
            except RuntimeError as exc:
                require(reason in str(exc), f"Unexpected error for {name}: {exc}")
                print(f"TAMPER PROBE [{name}]: REJECTED -> {exc}")
            else:
                raise RuntimeError(f"TAMPER SELF-TEST FAILED: {name} was not rejected")
    run_release_transition_positive_probe(repo_root)
    return len(probes)


def run_data_zip_tamper_self_tests(repo_root):
    sheet, stored, milne, trapped, unified_v3, blind_09 = (f"data/{name}" for name in DATA_FILES)
    fake_email = "fake.user" + chr(64) + "example.org"
    probes = (
        ("zip_crossed_wave_null", "crossed-wave null p0",
         lambda d: mutate_json(d / trapped, lambda x: x["crossed_wave_quadratic_null"].__setitem__("p0", 1.56))),
        ("zip_email_injection", "Email address found",
         lambda d: (d / "CREDITS.md").write_text((d / "CREDITS.md").read_text() + "\n" + fake_email)),
        ("zip_virial_ceiling", "GL(3) upper bound",
         lambda d: mutate_json(d / stored, lambda x: x["corotating_gl3_tensor_virial_fa32127d1"].__setitem__("exact_upper_bound", 0.35))),
        ("zip_empty_impedance", "impedance grid is incomplete",
         lambda d: mutate_json(d / sheet, lambda x: x["exact_impedance_alpha0"].clear())),
        ("zip_rescaled_delays", "crossing delay from profile",
         lambda d: mutate_json(d / milne, halve_crossing_delays)),
        ("zip_v3_pregeom_ppn_gamma", "eps_eta=0 D0s/D2 = -1/2",
         lambda d: mutate_json(d / unified_v3, lambda x: x["pregeometric_emergent_metric"]["epsilon_eta_0_pregeometric_tdiff"]["samples"][0].__setitem__("transverse_residue_ratio_D0s_over_D2", -0.25))),
        ("zip_v4_blind09_beltrami", "172.1 Beltrami ceiling cubic",
         lambda d: mutate_json(d / blind_09, lambda x: x["package_172"]["beltrami_core_finite_alpha_saturation"]["ceilings"][1].__setitem__("X_ceiling_exact", 49.0))),
        ("zip_v4_pkg173_lambda", "173.1 exact Lambda",
         lambda d: mutate_json(d / blind_09, lambda x: x["package_173"]["floquet_steepening_competition"]["competition_table"][0].__setitem__("Lambda", 0.01))),
        ("zip_v4_pkg173_parity", "173.4 even parity exponent q_even ~ 6",
         lambda d: mutate_json(d / blind_09, lambda x: x["package_173"]["characteristic_null_scattering"]["parity_exponents_n2048"].__setitem__("q_even", 4.0))),
        ("zip_missing_license", "Missing required standalone archive file: LICENSE",
         lambda d: (d / "LICENSE").unlink()),
        ("zip_extra_untracked_file", "Unexpected untracked file(s) outside MANIFEST_DATA_ZIP.sha256",
         lambda d: (d / "stray_zip_probe.txt").write_text("untracked\n", encoding="utf-8")),
        ("zip_changed_credits", "SHA-256 mismatch: CREDITS.md",
         lambda d: (d / "CREDITS.md").write_text((d / "CREDITS.md").read_text() + "\nTamper line\n")),
    )
    for name, reason, mutate in probes:
        with tempfile.TemporaryDirectory(prefix="det_s2_zip_tamper_") as tmp:
            replica = pathlib.Path(tmp)
            for relative_path in (*DATA_ZIP_FILES, "MANIFEST_DATA_ZIP.sha256"):
                destination = replica / relative_path
                destination.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(repo_root / relative_path, destination)
            mutate(replica)
            try:
                verify_standalone_data_zip(replica)
            except RuntimeError as exc:
                require(reason in str(exc), f"Unexpected error for {name}: {exc}")
                print(f"TAMPER PROBE [{name}]: REJECTED -> {exc}")
            else:
                raise RuntimeError(f"ZIP TAMPER SELF-TEST FAILED: {name} was not rejected")
    return len(probes)


def main(argv):
    repo_root = pathlib.Path(__file__).resolve().parent
    standalone_zip = (
        "--standalone-data-zip" in argv
        or ((repo_root / "MANIFEST_DATA_ZIP.sha256").is_file() and not (repo_root / "docs").is_dir())
    )
    if standalone_zip:
        entries, files_scanned = verify_standalone_data_zip(repo_root)
        print(
            f"PASS (STANDALONE DATA ZIP): {entries} MANIFEST_DATA_ZIP.sha256 entries, all {len(DATA_FILES)} benchmark JSON suites, "
            f"zero-assert AST audit, strict untracked-file check, and zero-email audit ({files_scanned} text files scanned)."
        )
        if "--self-test-tamper" in argv:
            probes = run_data_zip_tamper_self_tests(repo_root)
            print(f"PASS (STANDALONE DATA ZIP): All {probes}/{probes} tamper-detection probes rejected as expected.")
        return 0

    docs_checked, files_scanned = run_all_checks(repo_root)
    import runpy
    lab = runpy.run_path(str(repo_root / "lab/build.py"))
    lab["check"]()
    print(
        f"PASS: {len(RELEASE_FILES)} SHA-256 entries, selected numerical and formula checks "
        f"for {len(DATA_FILES)} benchmark summaries, row-and-column / ordered multi-value cell / key header-parameter BLIND_09 table binding, "
        f"cross-file DOI consistency, zero-assert AST audit, strict untracked-file check, DOI text references, "
        f"and local links/anchors ({files_scanned} text files scanned, {docs_checked} docs checked)."
    )
    if "--self-test-tamper" in argv:
        probes = run_tamper_self_tests(repo_root)
        print(f"PASS: All {probes}/{probes} tamper-detection probes rejected + 1/1 positive simulated release-DOI transition probe passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
