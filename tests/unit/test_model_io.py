import io
from zipfile import ZipFile, ZIP_DEFLATED

import torch

from peptdeep.model.model_interface import (
    ModelInterface,
    load_state_dict_from_file,
    save_state_dict,
)
from peptdeep.model.ms2 import pDeepModel
from peptdeep.pretrained_models import is_model_zip


class TinyModel(torch.nn.Module):
    def __init__(self):
        super().__init__()
        self.linear = torch.nn.Linear(4, 2)
        self.register_buffer("extra", torch.arange(3, dtype=torch.int32))


def _make_interface() -> ModelInterface:
    interface = ModelInterface(device="cpu")
    interface.build(TinyModel)
    return interface


def _make_zip_with_model(tmp_path, member_name: str, model_file):
    zip_path = tmp_path / "models.zip"
    with ZipFile(zip_path, "w", ZIP_DEFLATED) as model_zip:
        model_zip.write(model_file, member_name)
    return zip_path


def test_safetensors_state_dict_roundtrip(tmp_path):
    model_path = tmp_path / "model.safetensors"
    source = _make_interface()
    save_state_dict(source.model.state_dict(), str(model_path))

    target = _make_interface()
    target.load(str(model_path))

    assert model_path.read_bytes()[:2] != b"PK"
    for key, value in source.model.state_dict().items():
        assert torch.equal(target.model.state_dict()[key], value)


def test_safetensors_stream_roundtrip(tmp_path):
    model_path = tmp_path / "model.safetensors"
    source = _make_interface()
    save_state_dict(source.model.state_dict(), str(model_path))

    target = _make_interface()
    target.load(io.BytesIO(model_path.read_bytes()))

    for key, value in source.model.state_dict().items():
        assert torch.equal(target.model.state_dict()[key], value)


def test_safetensors_in_zip_can_be_loaded_via_pth_name(tmp_path):
    model_path = tmp_path / "ms2.safetensors"
    save_state_dict(_make_interface().model.state_dict(), str(model_path))
    zip_path = _make_zip_with_model(tmp_path, "generic/ms2.safetensors", model_path)

    target = _make_interface()
    target.load(str(zip_path), model_path_in_zip="generic/ms2.pth")

    assert is_model_zip(zip_path)

    state_dict = load_state_dict_from_file(str(model_path), torch.device("cpu"))
    assert "linear.weight" in state_dict


def test_pdeep_safetensors_roundtrip(tmp_path):
    model_path = tmp_path / "ms2.safetensors"
    source = pDeepModel(
        device="cpu",
        charged_frag_types=["b_z1", "y_z1"],
        nlayers=1,
        hidden=16,
    )
    source.save(str(model_path))

    target = pDeepModel(
        device="cpu",
        charged_frag_types=["b_z1"],
        nlayers=1,
        hidden=16,
    )
    target.load(str(model_path))

    assert target.model.supported_charged_frag_types == ["b_z1", "y_z1"]
    assert target._safe_to_predict
    for key, value in source.model.state_dict().items():
        assert torch.equal(target.model.state_dict()[key], value)
