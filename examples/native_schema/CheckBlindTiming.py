"""Verify column-one withholding with only generated MATLAB data."""
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.io import savemat

from blind_mat_timing import timing_payload


def main():
    with TemporaryDirectory() as tmp:
        file = Path(tmp) / "test.mat"
        for rows in (29, 31):
            matrix = np.arange(rows * 5, dtype=float).reshape(rows, 5, order="F")
            expected = matrix[:, 1:4].copy()
            for dummy in (np.nan, 1e12):
                matrix[:, 0] = dummy
                savemat(file, {
                    "prompt_times": matrix,
                    "prompt_start_time_marker": 70.0,
                    "running_time": 80.0,
                    "Fs": np.uint16(2048),
                    "EEG_data": np.full((rows + 1, 3), dummy),
                }, do_compression=True)
                terms = timing_payload(file)
                np.testing.assert_equal(terms["prompt_times"]["by_array"], expected)
                assert terms["prompt_times"]["withheld_label_column_numeric_bytes"] == 8 * rows


if __name__ == "__main__":
    main()
