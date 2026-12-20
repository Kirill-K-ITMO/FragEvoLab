"""Shared executable settings for every docking entry point."""
import json
from pathlib import Path

def settings(root):
    path = Path(root) / 'app_settings.json'
    data = json.loads(path.read_text(encoding='utf-8-sig')) if path.exists() else {}
    if not isinstance(data, dict):
        raise ValueError("app_settings.json must contain an object")
    return data

def vina_path(root, engine="vina"):
    if engine not in ("vina","quickvina2"):
        raise ValueError("Unknown docking engine")
    key = engine + "_executable"
    value = settings(root).get(key, "qvina2.1" if engine == "quickvina2" else "vina")
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f'app_settings.json: {key} must be a nonempty string')
    candidate = Path(value).expanduser()
    if not candidate.is_absolute() and (len(candidate.parts) > 1 or (Path(root)/candidate).is_file()):
        candidate = Path(root) / candidate
    return str(candidate)
