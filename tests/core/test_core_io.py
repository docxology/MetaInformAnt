"""Tests for I/O functionality."""

from __future__ import annotations

import functools
import gzip
import http.server
import stat
import tempfile
import threading
from collections.abc import Iterator
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pytest

from metainformant.core import io
from metainformant.core.io import paths


@pytest.fixture
def local_http_server(tmp_path: Path):
    """Serve deterministic HTTP fixtures through the real requests code path."""
    root = tmp_path / "http"
    root.mkdir()
    (root / "json").write_text('{"slideshow": {"title": "METAINFORMANT"}}')
    (root / "html").write_text("<html><body>local test html</body></html>")
    (root / "csv").write_text("species,value\nApis,1\n")

    class QuietHandler(http.server.SimpleHTTPRequestHandler):
        def log_message(self, format: str, *args: object) -> None:
            return

    handler = functools.partial(QuietHandler, directory=str(root))
    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        yield f"http://127.0.0.1:{server.server_port}"
    finally:
        server.shutdown()
        server.server_close()
        thread.join(timeout=5)


class TestIO:
    """Test enhanced I/O functionality."""

    @pytest.mark.network
    def test_download_file(self, local_http_server):
        """Test file download functionality over a local HTTP server."""
        with tempfile.TemporaryDirectory() as tmp_dir:
            tmp_path = Path(tmp_dir)
            url = f"{local_http_server}/json"
            dest_file = tmp_path / "test.json"

            success = io.download_file(url, dest_file)
            assert success
            assert dest_file.exists()
            content = dest_file.read_text()
            assert "slideshow" in content

    @pytest.mark.network
    def test_download_json(self, local_http_server):
        """Test JSON download functionality over a local HTTP server."""
        url = f"{local_http_server}/json"
        data = io.download_json(url)
        assert isinstance(data, dict)
        assert "slideshow" in data

    @pytest.mark.network
    def test_download_text(self, local_http_server):
        """Test text download functionality over a local HTTP server."""
        url = f"{local_http_server}/html"
        text = io.download_text(url)
        assert isinstance(text, str)
        assert "html" in text.lower()

    @pytest.mark.network
    def test_batch_download(self, local_http_server):
        """Test batch download functionality over a local HTTP server."""
        with tempfile.TemporaryDirectory() as tmp_dir:
            tmp_path = Path(tmp_dir)
            urls = [f"{local_http_server}/json"]

            results = io.batch_download(urls, tmp_path)
            assert isinstance(results, dict)
            assert len(results) == 1
            assert all(results.values())

    @pytest.mark.network
    def test_csv_download(self, local_http_server):
        """Test CSV download functionality over a local HTTP server."""
        url = f"{local_http_server}/csv"
        df = io.download_csv(url)
        assert hasattr(df, "shape")
        assert list(df.columns) == ["species", "value"]

    def test_gzipped_json_io(self, tmp_path):
        """Test gzipped JSON I/O operations."""
        test_data = {
            "large_list": list(range(1000)),
            "nested": {"deep": {"data": "value"}},
            "metadata": {"compressed": True},
        }

        gz_file = tmp_path / "compressed.json.gz"

        # Write compressed
        io.dump_json_gz(test_data, gz_file)
        assert gz_file.exists()

        # Read compressed
        loaded_data = io.load_json_gz(gz_file)
        assert loaded_data == test_data

    def test_pandas_csv_operations(self, tmp_path):
        """Test pandas CSV operations."""
        try:
            import pandas as pd

            # Create test DataFrame
            test_df = pd.DataFrame(
                {
                    "species": ["E_coli", "B_subtilis", "S_aureus"],
                    "gc_content": [0.507, 0.436, 0.328],
                    "genome_size": [4641652, 4215606, 2821337],
                }
            )

            csv_file = tmp_path / "test_data.csv"

            # Write CSV
            io.write_csv(test_df, csv_file)
            assert csv_file.exists()

            # Read CSV
            loaded_df = io.read_csv(csv_file)
            assert loaded_df.shape == test_df.shape
            assert list(loaded_df.columns) == list(test_df.columns)

            # Check data consistency
            assert loaded_df.loc[0, "species"] == "E_coli"
            assert abs(loaded_df.loc[0, "gc_content"] - 0.507) < 1e-6

        except ImportError as e:
            pytest.skip(f"pandas not available: {e}")

    def test_pandas_parquet_operations(self, tmp_path):
        """Test pandas Parquet operations (requires pyarrow or fastparquet)."""
        pytest.importorskip(
            "pyarrow",
            reason="Parquet support requires pyarrow or fastparquet. Install with: uv add pyarrow",
        )
        try:
            import pandas as pd

            # Create test DataFrame
            test_df = pd.DataFrame({"A": [1, 2, 3, 4, 5], "B": [10, 20, 30, 40, 50], "C": ["a", "b", "c", "d", "e"]})

            parquet_file = tmp_path / "test_data.parquet"

            # Write Parquet
            io.write_parquet(test_df, parquet_file)
            assert parquet_file.exists()

            # Read Parquet
            loaded_df = io.read_parquet(parquet_file)
            assert loaded_df.shape == test_df.shape
            assert list(loaded_df.columns) == list(test_df.columns)

        except ImportError as e:
            error_msg = str(e).lower()
            if "pyarrow" in error_msg or "fastparquet" in error_msg:
                pytest.skip("Parquet support requires pyarrow or fastparquet. Install with: uv add pyarrow")
            pytest.skip(f"pandas or parquet engine not available: {e}")

    @pytest.mark.network
    def test_io_error_handling(self):
        """Test error handling in I/O operations."""
        # Test with invalid URLs
        invalid_url = "http://127.0.0.1:9/file.txt"

        result = io.download_file(invalid_url, "/tmp/metainformant-test.txt", timeout=1)
        assert result is False

        json_result = io.download_json(invalid_url, timeout=1)
        assert json_result is None

        text_result = io.download_text(invalid_url, timeout=1)
        assert text_result is None

    def test_file_size_operations(self, tmp_path):
        """Test file size calculation operations."""
        # Create test file
        test_file = tmp_path / "size_test.txt"
        test_content = "This is test content for size calculation"
        test_file.write_text(test_content)

        size = paths.get_file_size(test_file)
        assert size == len(test_content.encode("utf-8"))

        # Test directory size
        dir_size = paths.get_directory_size(tmp_path)
        assert dir_size >= size

        # Test non-existent file
        non_existent = tmp_path / "does_not_exist.txt"
        size_non = paths.get_file_size(non_existent)
        assert size_non == 0


def test_ensure_directory_creates(tmp_path: Path) -> None:
    """Test directory creation."""
    p = tmp_path / "nested" / "dir"
    assert not p.exists()
    made = io.ensure_directory(p)
    assert made.exists() and made.is_dir()


def test_json_roundtrip(tmp_path: Path) -> None:
    """Test JSON roundtrip."""
    data = {"a": 1, "b": [1, 2, 3]}
    path = tmp_path / "data.json"
    io.dump_json(data, path)
    loaded = io.load_json(path)
    assert loaded == data


def test_json_gz_roundtrip(tmp_path: Path) -> None:
    """Test JSON gz roundtrip."""
    data = {"x": "y"}
    path = tmp_path / "data.json.gz"
    io.dump_json(data, path)
    loaded = io.load_json(path)
    assert loaded == data


def test_jsonl_roundtrip(tmp_path: Path) -> None:
    """Test JSONL roundtrip."""
    rows = [{"i": i} for i in range(5)]
    path = tmp_path / "rows.jsonl"
    io.write_jsonl(rows, path)
    read_back = list(io.read_jsonl(path))
    assert read_back == rows


def test_tsv_roundtrip(tmp_path: Path) -> None:
    """Test TSV roundtrip."""
    rows = [{"a": "1", "b": "2"}, {"a": "3", "b": "4"}]
    path = tmp_path / "rows.tsv"
    io.write_delimited(rows, path, delimiter="\t")
    read_back = list(io.read_delimited(path, delimiter="\t"))
    assert read_back == rows


def test_open_text_auto_handles_gz(tmp_path: Path) -> None:
    """Test gzip handling in text auto-open."""
    txt_gz = tmp_path / "hello.txt.gz"
    with io.open_text_auto(txt_gz, mode="wt") as fh:
        fh.write("hello world\n")
    with io.open_text_auto(txt_gz, mode="rt") as fh:
        content = fh.read()
    assert content.strip() == "hello world"


# Edge case tests
class TestIOEdgeCases:
    """Edge case tests for I/O functionality."""

    def test_read_delimited_empty_file(self, tmp_path: Path) -> None:
        """Test reading an empty delimited file."""
        empty_file = tmp_path / "empty.csv"
        empty_file.write_text("")

        result = list(io.read_delimited(empty_file))
        assert result == []

    def test_read_delimited_header_only(self, tmp_path: Path) -> None:
        """Test reading a delimited file with only headers, no data rows."""
        header_only = tmp_path / "header_only.csv"
        header_only.write_text("name,value,count\n")

        result = list(io.read_delimited(header_only))
        assert result == []

    def test_read_delimited_with_none_values(self, tmp_path: Path) -> None:
        """Test reading delimited file with missing values."""
        csv_file = tmp_path / "with_nulls.csv"
        csv_file.write_text("a,b,c\n1,,3\n,2,\n")

        result = list(io.read_delimited(csv_file))
        assert len(result) == 2
        # Explicitly empty fields stay empty strings.
        assert result[0]["b"] == ""
        assert result[1]["a"] == ""
        assert result[1]["c"] == ""

    def test_write_delimited_empty_rows(self, tmp_path: Path) -> None:
        """Test writing empty rows list creates empty file."""
        empty_csv = tmp_path / "empty_write.csv"
        io.write_delimited([], empty_csv)

        assert empty_csv.exists()
        content = empty_csv.read_text()
        assert content == ""

    def test_json_file_not_found(self, tmp_path: Path) -> None:
        """Test load_json raises FileNotFoundError for non-existent file."""
        non_existent = tmp_path / "does_not_exist.json"

        with pytest.raises(FileNotFoundError):
            io.load_json(non_existent)

    def test_json_invalid_syntax(self, tmp_path: Path) -> None:
        """Test load_json handles invalid JSON syntax."""
        from metainformant.core.io.errors import IOError as CoreIOError

        invalid_json = tmp_path / "invalid.json"
        invalid_json.write_text("{ invalid json syntax")

        with pytest.raises(CoreIOError):
            io.load_json(invalid_json)

    def test_dump_json_creates_parent_dirs(self, tmp_path: Path) -> None:
        """Test dump_json creates parent directories if they don't exist."""
        nested_path = tmp_path / "deep" / "nested" / "path" / "data.json"
        data = {"test": "data"}

        io.dump_json(data, nested_path)

        assert nested_path.exists()
        loaded = io.load_json(nested_path)
        assert loaded == data

    def test_read_csv_without_pandas(self, tmp_path: Path) -> None:
        """Test read_csv fallback behavior when pandas is available."""
        csv_file = tmp_path / "test.csv"
        csv_file.write_text("name,value\ntest,123\n")

        result = io.read_csv(csv_file)
        # Either pandas DataFrame or dict of lists
        assert result is not None

    def test_jsonl_empty_lines_skipped(self, tmp_path: Path) -> None:
        """Test that empty lines in JSONL are skipped."""
        jsonl_file = tmp_path / "with_blanks.jsonl"
        jsonl_file.write_text('{"a": 1}\n\n{"b": 2}\n\n\n{"c": 3}\n')

        result = list(io.read_jsonl(jsonl_file))
        assert len(result) == 3
        assert result[0] == {"a": 1}
        assert result[1] == {"b": 2}
        assert result[2] == {"c": 3}

    def test_download_file_invalid_url_returns_false(self, tmp_path: Path) -> None:
        """Test download_file returns False for malformed URLs."""
        dest = tmp_path / "test.txt"
        # Use clearly invalid URL
        result = io.download_file("not-a-valid-url", dest)
        assert result is False

    def test_ensure_directory_idempotent(self, tmp_path: Path) -> None:
        """Test ensure_directory can be called multiple times safely."""
        target = tmp_path / "test_dir"

        # First call creates directory
        result1 = io.ensure_directory(target)
        assert result1.exists()

        # Second call should not raise
        result2 = io.ensure_directory(target)
        assert result2.exists()
        assert result1 == result2

    def test_read_tsv_returns_list_of_lists(self, tmp_path: Path) -> None:
        """Test read_tsv returns list of lists format."""
        tsv_file = tmp_path / "test.tsv"
        tsv_file.write_text("a\tb\tc\n1\t2\t3\n4\t5\t6\n")

        result = io.read_tsv(tsv_file)
        assert len(result) == 3
        assert result[0] == ["a", "b", "c"]
        assert result[1] == ["1", "2", "3"]

    def test_write_tsv_handles_list_of_lists(self, tmp_path: Path) -> None:
        """Test write_tsv handles list of lists."""
        tsv_file = tmp_path / "output.tsv"
        data = [["a", "b"], ["1", "2"]]

        io.write_tsv(data, tsv_file)

        assert tsv_file.exists()
        content = tsv_file.read_text()
        assert "a\tb" in content
        assert "1\t2" in content

    def test_yaml_roundtrip(self, tmp_path: Path) -> None:
        """Test YAML write/read roundtrip (if PyYAML is available)."""
        yaml_file = tmp_path / "test.yaml"
        data = {"key": "value", "nested": {"list": [1, 2, 3]}}

        io.dump_yaml(data, yaml_file)
        assert yaml_file.exists()

        try:
            loaded = io.load_yaml(yaml_file)
            assert loaded["key"] == "value"
            assert loaded["nested"]["list"] == [1, 2, 3]
        except ImportError:
            pytest.skip("PyYAML not available")

    @pytest.mark.parametrize("kind", ["jsonl", "csv"])
    @pytest.mark.parametrize("compressed", [False, True])
    @pytest.mark.parametrize("interrupt", [False, True])
    def test_interleaved_atomic_row_writers(self, tmp_path: Path, kind: str, compressed: bool, interrupt: bool) -> None:
        from metainformant.core.utils.errors import IOError as CoreIOError

        write = io.write_jsonl if kind == "jsonl" else io.write_delimited
        read = io.read_jsonl if kind == "jsonl" else io.read_delimited
        path = tmp_path / (f"rows.{kind}" + (".gz" if compressed else ""))
        sibling = path.with_name(path.name + ".tmp")
        sibling.write_bytes(b"keep me")
        inner = [{"id": "2"}]
        outer = [{"id": "1"}, {"id": "3"}]

        def rows() -> Iterator[dict[str, str]]:
            yield outer[0]
            write(inner, path)
            assert list(read(path)) == inner
            if interrupt:
                raise RuntimeError("interrupted")
            yield outer[1]

        if interrupt:
            with pytest.raises(CoreIOError, match="interrupted"):
                write(rows(), path)
            assert list(read(path)) == inner
        else:
            write(rows(), path)
            assert list(read(path)) == outer

        assert sibling.read_bytes() == b"keep me"
        assert set(tmp_path.iterdir()) == {path, sibling}

    @pytest.mark.parametrize("atomic", [False, True])
    @pytest.mark.parametrize(("suffix", "delimiter"), [("csv", ","), ("tsv", "\t")])
    @pytest.mark.parametrize("empty", [False, True])
    def test_delimited_gzip_round_trip(
        self, tmp_path: Path, atomic: bool, suffix: str, delimiter: str, empty: bool
    ) -> None:
        path = tmp_path / f"rows.{suffix}.gz"
        sibling = path.with_name(path.name + ".tmp")
        sibling.write_text("unrelated")
        rows = [] if empty else [{"id": "1", "label": "café,\tfield\ncontinued"}]
        io.write_delimited(iter(rows), path, delimiter=delimiter, atomic=atomic)
        data = path.read_bytes()
        assert data.startswith(b"\x1f\x8b")
        assert bool(gzip.decompress(data)) == bool(rows)
        assert list(io.read_delimited(path, delimiter=delimiter)) == rows
        assert sibling.read_text() == "unrelated"
        assert set(tmp_path.iterdir()) == {path, sibling}

    @pytest.mark.parametrize(
        ("content", "reason", "line"),
        [("a,a\n", "duplicate", 1), ("a,b\n\n1,2,3\n", "surplus", 3), ('a,b\n"x\ny",2,3\n', "surplus", 3)],
    )
    def test_delimited_rejects_ambiguous_records(self, tmp_path: Path, content: str, reason: str, line: int) -> None:
        from metainformant.core.utils.errors import IOError as CoreIOError

        path = tmp_path / "ambiguous.csv"
        path.write_text(content)
        with pytest.raises(CoreIOError, match=rf"ambiguous\.csv.*{reason}.*line {line}"):
            list(io.read_delimited(path))

    def test_delimited_pads_short_rows_and_skips_blank_lines(self, tmp_path: Path) -> None:
        path = tmp_path / "short.csv"
        path.write_text('a,b,c\n\n"x,y",z\n')
        assert list(io.read_delimited(path)) == [{"a": "x,y", "b": "z", "c": ""}]

    def test_atomic_write_json(self, tmp_path: Path) -> None:
        """Test atomic write leaves no temp files on success."""
        json_file = tmp_path / "atomic.json"
        data = {"atomic": True}

        io.dump_json(data, json_file, atomic=True)

        assert json_file.exists()
        # Temp file should be cleaned up
        temp_file = json_file.with_suffix(".json.tmp")
        assert not temp_file.exists()

        loaded = io.load_json(json_file)
        assert loaded == data

    def test_atomic_json_failure_leaves_no_temp_file(self, tmp_path: Path) -> None:
        from metainformant.core.io.errors import IOError as CoreIOError

        json_file = tmp_path / "doomed.json"

        with pytest.raises(CoreIOError):
            io.dump_json({"bad": {1, 2}}, json_file, atomic=True)  # sets are not JSON-serializable

        assert not json_file.exists()
        assert not json_file.with_suffix(".json.tmp").exists()

    @pytest.mark.parametrize("suffix", [".csv", ".csv.gz"])
    @pytest.mark.parametrize(("atomic", "failure"), [(False, "producer"), (False, "header"), (True, "mid-write")])
    def test_delimited_failure_preserves_destination(
        self, tmp_path: Path, suffix: str, atomic: bool, failure: str
    ) -> None:
        from metainformant.core.io.errors import IOError as CoreIOError

        csv_file = tmp_path / f"doomed{suffix}"
        if not atomic:
            csv_file.write_bytes(b"previous contents")

        class BadRow(dict):
            def keys(self):
                raise RuntimeError("header")

            def get(self, key, default=None):
                raise RuntimeError("exploded mid-write")

        def rows() -> Iterator[dict[str, int]]:
            if failure == "producer":
                raise RuntimeError("producer")
            if failure == "header":
                yield BadRow(a=1)
            yield {"a": 1}
            yield BadRow(a=2)

        with pytest.raises(CoreIOError, match=failure):
            io.write_delimited(rows(), csv_file, atomic=atomic)
        if atomic:
            assert not csv_file.exists()
        else:
            assert csv_file.read_bytes() == b"previous contents"
        assert set(tmp_path.iterdir()) == (set() if atomic else {csv_file})

    @pytest.mark.parametrize("suffix", [".json", ".json.gz"])
    @pytest.mark.parametrize("serialization_fails", [False, True])
    def test_atomic_json_preserves_another_writers_temporary_path(
        self, tmp_path: Path, suffix: str, serialization_fails: bool
    ) -> None:
        from metainformant.core.io.errors import IOError as CoreIOError

        path = tmp_path / f"shared{suffix}"
        foreign = path.with_suffix(path.suffix + ".tmp")
        foreign.write_bytes(b"another writer owns these bytes")
        before = foreign.stat()
        if serialization_fails:
            with pytest.raises(CoreIOError):
                io.dump_json({"invalid": {1, 2}}, path)
        else:
            io.dump_json({"complete": True}, path)
            assert io.load_json(path) == {"complete": True}

        assert foreign.read_bytes() == b"another writer owns these bytes"
        after = foreign.stat()
        assert (after.st_dev, after.st_ino, after.st_mode, after.st_size, after.st_mtime_ns, after.st_ctime_ns) == (
            before.st_dev,
            before.st_ino,
            before.st_mode,
            before.st_size,
            before.st_mtime_ns,
            before.st_ctime_ns,
        )
        expected = {foreign} if serialization_fails else {foreign, path}
        assert set(tmp_path.iterdir()) == expected

    @pytest.mark.parametrize("suffix", [".json", ".json.gz"])
    def test_atomic_json_concurrent_writes_publish_complete_values(self, tmp_path: Path, suffix: str) -> None:
        path = tmp_path / f"shared{suffix}"
        values = [{"writer": i, "payload": str(i) * 65536} for i in range(8)]
        start = threading.Barrier(len(values), timeout=10)

        def publish(value: dict[str, object]) -> None:
            start.wait()
            io.dump_json(value, path)
            assert io.load_json(path) in values

        with ThreadPoolExecutor(max_workers=len(values)) as pool:
            list(pool.map(publish, values))
        assert io.load_json(path) in values
        assert set(tmp_path.iterdir()) == {path}

    @pytest.mark.parametrize("suffix", [".json", ".json.gz"])
    def test_atomic_json_serialization_failure_preserves_published_value(self, tmp_path: Path, suffix: str) -> None:
        from metainformant.core.io.errors import IOError as CoreIOError

        path = tmp_path / f"published{suffix}"
        io.dump_json({"preserved": [1, 2, 3]}, path, atomic=False)
        before_bytes = path.read_bytes()
        before = path.stat()
        with pytest.raises(CoreIOError):
            io.dump_json({"invalid": {1, 2}}, path)
        assert path.read_bytes() == before_bytes
        after = path.stat()
        assert (after.st_dev, after.st_ino, after.st_mode, after.st_size, after.st_mtime_ns, after.st_ctime_ns) == (
            before.st_dev,
            before.st_ino,
            before.st_mode,
            before.st_size,
            before.st_mtime_ns,
            before.st_ctime_ns,
        )
        assert set(tmp_path.iterdir()) == {path}

    def test_atomic_json_replacing_directory_refuses_and_retains_entries(self, tmp_path: Path) -> None:
        from metainformant.core.io.errors import IOError as CoreIOError

        path = tmp_path / "directory.json"
        path.mkdir()
        marker = path / "retained"
        marker.write_bytes(b"owned data")
        with pytest.raises(CoreIOError):
            io.dump_json({"cannot": "replace directory"}, path)
        assert marker.read_bytes() == b"owned data"
        assert set(tmp_path.iterdir()) == {path}

    @pytest.mark.parametrize("suffix", [".json", ".json.gz"])
    @pytest.mark.parametrize("mode", [0o444, 0o640, 0o644])
    def test_atomic_json_preserves_existing_permissions(self, tmp_path: Path, suffix: str, mode: int) -> None:
        path = tmp_path / f"published{suffix}"
        io.dump_json({"old": True}, path, atomic=False)
        path.chmod(mode)
        io.dump_json({"new": True}, path)
        assert io.load_json(path) == {"new": True}
        assert stat.S_IMODE(path.stat().st_mode) == mode
        assert set(tmp_path.iterdir()) == {path}

    @pytest.mark.parametrize("suffix", [".json", ".json.gz"])
    def test_atomic_json_staging_remains_private(self, tmp_path: Path, suffix: str) -> None:
        path = tmp_path / f"published{suffix}"
        io.dump_json({"old": True}, path, atomic=False)
        path.chmod(0o640)
        observed = []

        class InspectStaging(dict):
            def items(self):
                staging = [p for p in tmp_path.iterdir() if p != path]
                assert len(staging) == 1
                observed.append(stat.S_IMODE(staging[0].stat().st_mode))
                return super().items()

        io.dump_json(InspectStaging(new=True), path)
        assert observed == [0o600]
        assert io.load_json(path) == {"new": True}
        assert set(tmp_path.iterdir()) == {path}
