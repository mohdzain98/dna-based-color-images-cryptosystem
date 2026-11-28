"""Encryption and decryption as named stages, for step-by-step progress.

Each backend's run is split into the cipher's own steps (key setup, the
seven encryption steps or their reverses) so the CLI can show a progress
bar. Stages call the same step functions as `encrypt_image` and
`decrypt_image`, in the same order, so the output is identical.
"""

from collections.abc import Callable
from typing import Literal

import cv2
import numpy as np
from numpy.typing import NDArray

from dbcic.cryptosystem import Decryption, Encryption
from dbcic.pipeline import (
    Backend,
    build_params,
    check_backend,
    check_image,
    load_rust,
)

U8 = NDArray[np.uint8]
Stage = tuple[str, Callable[[dict], None]]
Direction = Literal["encrypt", "decrypt"]


def _bgr(r: U8, g: U8, b: U8) -> U8:
    """Merge r, g, b planes into a cv2-style BGR image."""
    return cv2.merge((b, g, r))


def _rgb(image: U8) -> list[U8]:
    """Split a BGR image into contiguous r, g, b planes."""
    b, g, r = cv2.split(image)
    return [np.ascontiguousarray(c) for c in (r, g, b)]


def _python_stages(direction: Direction, key: str) -> list[Stage]:
    """Stages of the original Python code (applyEncryption / applyDecryption)."""

    def setup(s: dict) -> None:
        s["p"] = build_params(s["image"], key)
        s["c"] = (Encryption if direction == "encrypt" else Decryption)(s["image"])
        s["x"] = _rgb(s["image"])

    def finish(s: dict) -> None:
        planes = [s["c"].toMatrix(c) for c in s["x"]]
        s["out"] = _bgr(*planes) if direction == "encrypt" else s["out"]

    if direction == "encrypt":
        return [
            ("Key setup", setup),
            ("Inter-channel mixing", lambda s: s.update(x=s["c"].interMix(*s["x"]))),
            ("Mix rows", lambda s: s.update(x=s["c"].mixRows(*s["x"], s["p"].IV))),
            ("Arnold cat map", lambda s: s.update(x=s["c"].applyACM_numba(*s["x"]))),
            ("Spiral mixing", lambda s: s.update(x=s["c"].spiralMixing(*s["x"]))),
            (
                "DNA encoding",
                lambda s: s.update(x=s["c"].encoding(*s["x"], s["p"].rm1)),
            ),
            (
                "DNA substitution",
                lambda s: s.update(
                    x=s["c"].substitution(*s["x"], s["p"].dsm, s["p"].rm3)
                ),
            ),
            (
                "DNA decoding",
                lambda s: s.update(x=s["c"].decoding(*s["x"], s["p"].rm4)),
            ),
            ("Cipher image", finish),
        ]

    def to_planes(s: dict) -> None:
        s["x"] = [s["c"].toMatrix(c) for c in s["c"].decoding(*s["x"], s["p"].rm1)]

    return [
        ("Key setup", setup),
        ("DNA encoding", lambda s: s.update(x=s["c"].encoding(*s["x"], s["p"].rm4))),
        (
            "Reverse DNA substitution",
            lambda s: s.update(
                x=s["c"].revSubstitution(*s["x"], s["p"].dsm, s["p"].rm3)
            ),
        ),
        ("DNA decoding", to_planes),
        (
            "Reverse spiral mixing",
            lambda s: s.update(x=s["c"].revSpiralMixing(*s["x"])),
        ),
        (
            "Reverse Arnold cat map",
            lambda s: s.update(x=s["c"].applyRevACM_numba(*s["x"])),
        ),
        (
            "Reverse mix rows",
            lambda s: s.update(x=s["c"].revmixRows(*s["x"], s["p"].IV)),
        ),
        (
            "Reverse inter-channel mixing",
            lambda s: s.update(x=s["c"].revInterMix(*s["x"])),
        ),
        ("Plain image", lambda s: s.update(out=_bgr(*s["x"]))),
    ]


def _fast_stages(direction: Direction, key: str, backend: Backend) -> list[Stage]:
    """Stages for the NumPy/Numba module or the Rust extension (same step names)."""
    if backend == "numba":
        from dbcic import numba_cipher as m
    else:
        m = load_rust()

    def rev_sub(bases: U8, k: tuple) -> U8:
        """Reverse substitution; the two modules name it differently."""
        if backend == "numba":
            return m.dna_substitute(bases, k[4], k[2], reverse=True)
        return m.dna_rev_substitute(bases, k[4], k[2])

    def rev_acm(planes: list[U8]) -> tuple:
        """Reverse ACM; the two modules name it differently."""
        if backend == "numba":
            return m.apply_acm(*planes, reverse=True)
        return m.rev_apply_acm(*planes)

    def setup(s: dict) -> None:
        h, w = s["image"].shape[:2]
        s["h"], s["w"] = h, w
        s["k"] = m.derive_keys(key, h, w)  # (iv, rm1, rm3, rm4, dsm)
        s["x"] = _rgb(s["image"])

    def per_channel(fn: Callable[..., U8]) -> Callable[[dict], None]:
        return lambda s: s.update(x=[fn(c, s) for c in s["x"]])

    def to_plane(rm: int) -> Callable[[dict], None]:
        return per_channel(
            lambda c, s: m.dna_decode(c, s["k"][rm]).reshape(s["h"], s["w"])
        )

    if direction == "encrypt":
        return [
            ("Key setup", setup),
            ("Inter-channel mixing", lambda s: s.update(x=list(m.inter_mix(*s["x"])))),
            ("Mix rows", per_channel(lambda c, s: m.mix_rows(c, s["k"][0]))),
            ("Arnold cat map", lambda s: s.update(x=list(m.apply_acm(*s["x"])))),
            ("Spiral mixing", per_channel(lambda c, s: m.spiral_mixing(c))),
            ("DNA encoding", per_channel(lambda c, s: m.dna_encode(c, s["k"][1]))),
            (
                "DNA substitution",
                per_channel(lambda c, s: m.dna_substitute(c, s["k"][4], s["k"][2])),
            ),
            ("DNA decoding", to_plane(3)),
            ("Cipher image", lambda s: s.update(out=_bgr(*s["x"]))),
        ]
    return [
        ("Key setup", setup),
        ("DNA encoding", per_channel(lambda c, s: m.dna_encode(c, s["k"][3]))),
        ("Reverse DNA substitution", per_channel(lambda c, s: rev_sub(c, s["k"]))),
        ("DNA decoding", to_plane(1)),
        ("Reverse spiral mixing", per_channel(lambda c, s: m.rev_spiral_mixing(c))),
        ("Reverse Arnold cat map", lambda s: s.update(x=list(rev_acm(s["x"])))),
        ("Reverse mix rows", per_channel(lambda c, s: m.rev_mix_rows(c, s["k"][0]))),
        (
            "Reverse inter-channel mixing",
            lambda s: s.update(x=list(m.rev_inter_mix(*s["x"]))),
        ),
        ("Plain image", lambda s: s.update(out=_bgr(*s["x"]))),
    ]


def stages(
    direction: Direction, image: U8, key: str, backend: Backend = "python"
) -> tuple[dict, list[Stage]]:
    """Validate the inputs and return (state, stages) for one run.

    Run every stage on the state in order; the result is in state["out"].
    """
    check_backend(backend)
    check_image(image)
    state = {"image": np.ascontiguousarray(image)}
    if backend == "python":
        return state, _python_stages(direction, key)
    return state, _fast_stages(direction, key, backend)


def run_stages(
    direction: Direction, image: U8, key: str, backend: Backend = "python"
) -> U8:
    """Run all stages without a progress bar and return the output image."""
    state, steps = stages(direction, image, key, backend)
    for _, step in steps:
        step(state)
    return state["out"]
