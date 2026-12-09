"""Download selected pinned sources safely, resuming a byte range when supported."""
import argparse
import re
import shutil
import time
from urllib.error import HTTPError
from urllib.request import Request, urlopen

try:
    from .verify_data import ROOT, entries, sources, verify
except ImportError:
    from verify_data import ROOT, entries, sources, verify


def transfer(url, partial):
    start = partial.stat().st_size if partial.exists() else 0
    headers = {'Accept-Encoding': 'identity', 'User-Agent': 'genetic-variant-classification/1'}
    if start:
        headers['Range'] = f'bytes={start}-'
    with urlopen(Request(url, headers=headers), timeout=60) as response:
        if response.status == 206:
            match = re.fullmatch(r'bytes (\d+)-(\d+)/(\d+|\*)', response.headers.get('Content-Range', ''))
            if not match or int(match[1]) != start:
                raise OSError('Geçersiz Content-Range')
        elif response.status == 200:
            start = 0
        else:
            raise OSError(f'Beklenmeyen HTTP durumu {response.status}')
        with partial.open('ab' if start else 'wb') as stream:
            shutil.copyfileobj(response, stream, length=1024**2)


def download(entry):
    target = ROOT / entry['path']
    if target.exists():
        verify(target, entry)
        return
    target.parent.mkdir(parents=True, exist_ok=True)
    partial = target.with_suffix(target.suffix + '.part')
    for attempt in range(3):
        if partial.exists():
            try:
                verify(partial, entry)
            except ValueError:
                pass
            else:
                partial.replace(target)
                return
        try:
            transfer(entry['url'], partial)
            try:
                verify(partial, entry)
            except ValueError:
                expected = entry.get('bytes')
                if expected is None or partial.stat().st_size >= expected:
                    partial.unlink()
                raise
            if target.exists():
                verify(target, entry)
                return
            partial.replace(target)
            return
        except (OSError, ValueError) as exc:
            if isinstance(exc, HTTPError) and exc.code == 416:
                partial.unlink(missing_ok=True)
            if attempt == 2:
                raise ValueError(f"{entry['path']} alınamadı ({exc}). Manuel kurulum için docs/DATA_DOWNLOAD_GUIDE.md.") from exc
            time.sleep(2 ** attempt)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', choices=['all', *sources()])
    for _, entry in entries(parser.parse_args().source):
        download(entry)
        print(f"Hazır {entry['path']}")


if __name__ == '__main__':
    try:
        main()
    except (OSError, ValueError) as exc:
        raise SystemExit(str(exc))

