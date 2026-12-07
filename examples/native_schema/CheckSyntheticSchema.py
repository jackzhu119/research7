"""Exercise metadata-only validation with a compressed synthetic MATLAB file."""
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.io import savemat

from zip_range_mat_schema import sensors_and_schema


def main():
    with TemporaryDirectory() as tmp:
        target = Path(tmp) / "synthetic.mat"
        savemat(
            target,
            {
                "channel_names": np.array(["C3", "Cz", "C4"], dtype=object),
                "EEG_data": np.zeros((2048, 3)),
                "Fs": 2048,
                "Photodiode": np.zeros((2048, 1)),
                "prompt_times": np.zeros((3, 5)),
            },
            do_compression=True,
        )
        found = sensors_and_schema(target)
        assert found["eeg_array_shape"] == [2048, 3]
        assert found["channel_names"] == ["C3", "Cz", "C4"]
        assert found["native_fs"] == 2048
        assert found["explicit_named_candidate_variables"] == ["Photodiode"]
        assert not found["external_clock_certified"]
        assert not found["trigger_waveforms_opened"]


if __name__ == "__main__":
    main()
