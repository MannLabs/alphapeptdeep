import numpy as np
import pandas as pd

from peptdeep.model.ms2 import pDeepModel


def test_unsorted_ms2_predictions_preserve_fragment_positions():
    model = pDeepModel(device="cpu")
    precursors = pd.DataFrame({"nAA": [4, 3, 4]})
    model._prepare_predict_data_df(precursors)
    n_types = len(model.charged_frag_types)

    # The shorter peptide is processed first and occupies rows 3 and 4.
    model._set_batch_predict_data(
        precursors.iloc[[1]], np.ones((1, 2, n_types), dtype=np.float32)
    )
    intensities = np.zeros((2, 3, n_types), dtype=np.float32)
    intensities[0, 0, :] = 1
    intensities[1, 2, :] = 1
    model._set_batch_predict_data(precursors.iloc[[0, 2]], intensities)

    expected = np.zeros((8, n_types), dtype=np.float32)
    expected[[0, 3, 4, 7], :] = 1
    np.testing.assert_array_equal(model.predict_df.to_numpy(), expected)
