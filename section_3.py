def download(url, destination):
    destination = Path(destination)
    temporary = destination.with_suffix(destination.suffix + ".part")
    last_error = None

    for attempt in range(1, 4):
        try:
            print(
                f"Downloading {destination.name}, attempt {attempt}",
                flush=True,
            )

            with requests.get(
                url, stream=True, timeout=(30, 300)
            ) as response:
                response.raise_for_status()

                with temporary.open("wb") as handle:
                    for block in response.iter_content(
                        chunk_size=2**20
                    ):
                        if block:
                            handle.write(block)

            if not temporary.exists() or temporary.stat().st_size == 0:
                raise ValueError("Empty download")

            temporary.replace(destination)
            track(destination)

            SOURCES.append({
                "url": url,
                "file": str(destination),
                "download_UTC": datetime.now(timezone.utc).isoformat(),
                "sha256": USED[str(destination)],
            })

            return destination

        except Exception as exc:
            last_error = exc
            temporary.unlink(missing_ok=True)

            if attempt < 3:
                time.sleep(3 * attempt)

    raise RuntimeError(f"Download failed: {url}") from last_error


def extract_archive(archive_path):
    """Reject path escapes, links and special archive files."""
    root = DATA.resolve()

    with tarfile.open(archive_path, mode="r:*") as archive:
        for member in archive:
            target = (DATA / member.name).resolve()

            if not target.is_relative_to(root):
                raise ValueError(
                    f"Unsafe archive path: {member.name}"
                )

            if member.isdir():
                target.mkdir(parents=True, exist_ok=True)

            elif member.isfile():
                target.parent.mkdir(parents=True, exist_ok=True)
                source = archive.extractfile(member)

                if source is None:
                    raise ValueError(
                        f"Cannot extract {member.name}"
                    )

                with source, target.open("wb") as handle:
                    shutil.copyfileobj(source, handle)

            else:
                raise ValueError(
                    f"Unsupported archive entry: {member.name}"
                )


def profile(cohort, filename):
    directory = DATA / STUDIES[cohort]
    matches = list(directory.rglob(filename))

    if len(matches) != 1:
        raise ValueError(
            f"Expected exactly one {cohort}/{filename}; "
            f"found {len(matches)}"
        )

    return track(matches[0])


def readtab(path, **kwargs):
    return pd.read_csv(
        path, sep="\t", low_memory=False, **kwargs
    )