#!/usr/bin/env python3
"""Emit shell export statements from a flat YAML config file.

Usage: python3 shell/parse_config.py config/config.yaml

Falls back to a simple line-by-line parser when PyYAML is not installed,
which covers every case in the flat config.yaml we use.
"""
import sys


def _parse_simple(path):
    """Minimal line-by-line parser for flat YAML (no PyYAML required)."""
    cfg = {}
    with open(path) as fh:
        for line in fh:
            line = line.rstrip('\n')
            stripped = line.strip()
            if not stripped or stripped.startswith('#'):
                continue
            if ':' not in line:
                continue
            key, _, rest = line.partition(':')
            key = key.strip()
            rest = rest.strip()
            # strip trailing inline comment (must be preceded by whitespace)
            for sep in (' #', '\t#'):
                idx = rest.find(sep)
                if idx >= 0:
                    rest = rest[:idx].strip()
            # inline list: [23, 25, ...]
            if rest.startswith('[') and rest.endswith(']'):
                inner = rest[1:-1]
                items = [x.strip() for x in inner.split(',')]
                rest = ' '.join(items)
            else:
                # strip surrounding quotes
                if len(rest) >= 2 and rest[0] == rest[-1] and rest[0] in ('"', "'"):
                    rest = rest[1:-1]
            cfg[key] = rest
    return cfg


def main():
    if len(sys.argv) < 2:
        print("Usage: parse_config.py <config.yaml>", file=sys.stderr)
        sys.exit(1)

    path = sys.argv[1]

    try:
        import yaml
        with open(path) as fh:
            cfg = yaml.safe_load(fh)
        if not isinstance(cfg, dict):
            raise ValueError(f"{path} must be a YAML mapping")
    except ImportError:
        cfg = _parse_simple(path)

    for key, value in cfg.items():
        ku = key.upper()
        if isinstance(value, list):
            val = ' '.join(str(x) for x in value)
        elif value is None:
            val = ''
        else:
            val = str(value)
        safe = val.replace("'", "'\\''")
        print(f"export {ku}='{safe}'")


if __name__ == '__main__':
    main()
