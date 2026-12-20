"""Read the numbered text records of a MetaFluor region file."""

import hashlib
from importlib.metadata import version
from pathlib import Path

from oscarkit._reader_layout import ReaderError
from oscarkit.model import RoiOutline, RoiOutlines


def _polygon(line: str) -> RoiOutline:
    fields: dict[int, list[int]] = {}
    for chunk in line.split(","):
        key, *values = map(int, chunk.split())
        if key in fields or not values:
            raise ValueError("Missing or repeated field.")
        fields[key] = values
    # Both observed types store explicit vertices. An unknown type or a
    # shifted frame needs separate verification before using its coordinates.
    if fields[0] not in ([3], [5]):
        raise ValueError("Unsupported ROI shape.")
    if fields[3] != [0, 0]:
        raise ValueError("Unsupported coordinate metadata in field 3.")
    (number,) = fields[7]
    count, *pairs = fields[6]
    if number < 1 or count < 3 or len(pairs) != count * 2:
        raise ValueError("Check the ROI number and vertex count.")
    polygon = RoiOutline(
        source_roi_id=f"R{number}",
        vertices_px=tuple(zip(pairs[::2], pairs[1::2], strict=True)),
    )
    if tuple(fields[2]) != polygon.box_px[:2]:
        raise ValueError("The vertices disagree with the reported ROI location.")
    return polygon


def read_roi_outlines(
    path: str | Path, *, image_size_px: tuple[int, int] | None = None
) -> RoiOutlines:
    """Read recorded polygons from a MetaFluor .RGN file.

    Coordinates are image pixels from the top left. Supply (width, height)
    only when known. Match the polygons with Draft.set_roi_outlines before
    using them to locate measured signals.
    """
    source = Path(path)
    data = source.read_bytes()
    try:
        text = data.decode("utf-8-sig")
    except UnicodeDecodeError as exc:
        raise ReaderError(f"{source.name} is not a text ROI file.") from exc
    polygons = []
    for i, line in enumerate(text.splitlines(), 1):
        if not line.strip():
            continue
        try:
            polygon = _polygon(line)
        except (ValueError, KeyError) as exc:
            raise ReaderError(
                f"{source.name}, line {i}. Invalid ROI record ({exc})."
            ) from exc
        polygons.append(polygon)
    return RoiOutlines(
        filename=source.name,
        _source_bytes=data,
        sha256=hashlib.sha256(data).hexdigest(),
        reader="MetaFluor RGN",
        reader_version=version("oscarkit"),
        polygons=tuple(polygons),
        image_size_px=image_size_px,
    )
