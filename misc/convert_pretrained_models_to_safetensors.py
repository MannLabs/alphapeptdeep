#!/usr/bin/env python
"""Convert a pretrained model zip from PyTorch checkpoints to safetensors.

The pretrained archive used by AlphaPeptDeep contains one PyTorch checkpoint per
model, next to text/YAML metadata named after the checkpoint. This script
rewrites every ``*.pth`` (and ``*.pt``/``*.ckpt``/``*.bin``) member as
``*.safetensors`` and renames the associated metadata accordingly. All other
members are copied unchanged.

Example::

    python misc/convert_pretrained_models_to_safetensors.py \
        pretrained_models_v3.zip pretrained_models_v3_safetensors.zip

The SHA256 digest of the resulting archive is printed so it can be published
next to the download.
"""

import argparse
import hashlib
import io
import os
import tempfile
from typing import Dict
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

import torch
from safetensors.torch import save_file

TORCH_SUFFIXES = (".pth", ".pt", ".ckpt", ".bin")


def _load_state_dict(data: bytes) -> Dict[str, torch.Tensor]:
    try:
        return torch.load(io.BytesIO(data), map_location="cpu", weights_only=True)
    except TypeError:  # torch < 2.0
        return torch.load(io.BytesIO(data), map_location="cpu")


def _sha256(filename: str) -> str:
    digest = hashlib.sha256()
    with open(filename, "rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def convert(input_zip: str, output_zip: str) -> str:
    with ZipFile(input_zip) as source:
        members = source.infolist()
        names = {member.filename for member in members}
        replacements = {}
        for name in names:
            base, suffix = os.path.splitext(name)
            if suffix.lower() in TORCH_SUFFIXES:
                replacements[name] = base + ".safetensors"

        renamed = {}
        for name in names:
            for old_weight, new_weight in replacements.items():
                if name == old_weight:
                    renamed[name] = new_weight
                    break
                if name.startswith(old_weight + "."):
                    renamed[name] = new_weight + name[len(old_weight) :]
                    break

        with ZipFile(output_zip, "w", ZIP_DEFLATED) as target:
            for member in members:
                data = source.read(member.filename)
                output_name = renamed.get(member.filename, member.filename)
                if member.filename in replacements:
                    data = _serialize_state_dict(_load_state_dict(data))
                # Preserve the original timestamp/attributes so that converting
                # the same archive twice yields the same digest.
                info = ZipInfo(output_name, date_time=member.date_time)
                info.compress_type = member.compress_type
                info.external_attr = member.external_attr
                info.create_system = member.create_system
                target.writestr(info, data)

    return _sha256(output_zip)


def _serialize_state_dict(state_dict: Dict[str, torch.Tensor]) -> bytes:
    with tempfile.NamedTemporaryFile(suffix=".safetensors", delete=False) as handle:
        tmp_name = handle.name
    try:
        save_file(
            {
                key: value.detach().cpu().contiguous()
                for key, value in state_dict.items()
            },
            tmp_name,
        )
        with open(tmp_name, "rb") as handle:
            return handle.read()
    finally:
        os.unlink(tmp_name)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "input_zip", help="Pretrained model zip with PyTorch checkpoints"
    )
    parser.add_argument("output_zip", help="Output zip with safetensors checkpoints")
    args = parser.parse_args()

    digest = convert(args.input_zip, args.output_zip)
    print(f"Wrote {args.output_zip}")
    print(f"SHA256: {digest}")


if __name__ == "__main__":
    main()
