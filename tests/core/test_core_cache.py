"""Comprehensive tests for core.io.cache module."""

from __future__ import annotations

from pathlib import Path

from metainformant.core.io import cache as core_cache


class TestCacheEntry:
    """Tests for CacheEntry class."""

    def test_cache_entry_creation(self) -> None:
        """Test creating a cache entry."""
        entry = core_cache.CacheEntry(value={"test": 1}, ttl_seconds=3600)
        assert entry.value == {"test": 1}
        assert not entry.is_expired()  # is_expired is a method

    def test_cache_entry_no_ttl(self) -> None:
        """Test entry without TTL never expires."""
        entry = core_cache.CacheEntry(value="data", ttl_seconds=None)
        assert not entry.is_expired()  # is_expired is a method
        assert entry.time_to_expiry() is None  # time_to_expiry is a method

    def test_cache_entry_expired(self) -> None:
        """Test expired entry detection with short TTL."""
        entry = core_cache.CacheEntry(value="old", ttl_seconds=0)
        assert entry.expires_at == entry.created_at
        assert entry.time_to_expiry() == 0
        assert entry.is_expired()
        assert core_cache.CacheEntry.from_dict(entry.to_dict()).is_expired()

    def test_cache_entry_to_dict_from_dict(self) -> None:
        """Test serialization roundtrip."""
        original = core_cache.CacheEntry(value={"key": "value"}, ttl_seconds=3600)
        as_dict = original.to_dict()
        restored = core_cache.CacheEntry.from_dict(as_dict)
        assert restored.value == original.value


class TestJsonCache:
    """Tests for JsonCache class."""

    def test_json_cache_set_get(self, tmp_path: Path) -> None:
        """Test basic set and get operations."""
        cache = core_cache.JsonCache(tmp_path / "cache", ttl_seconds=3600)
        cache.set("key1", {"data": 123})
        result = cache.get("key1")
        assert result == {"data": 123}

    def test_json_cache_get_missing(self, tmp_path: Path) -> None:
        """Test getting non-existent key returns default."""
        cache = core_cache.JsonCache(tmp_path / "cache")
        result = cache.get("missing", default="fallback")
        assert result == "fallback"

    def test_json_cache_get_expired(self, tmp_path: Path) -> None:
        """Test expired entries return default."""
        cache = core_cache.JsonCache(tmp_path / "cache", ttl_seconds=1)
        cache.set("key", "value", ttl_seconds=0)  # Immediately expired
        assert cache.get("key", default="expired") == "expired"
        assert cache.size() == 0

    def test_json_cache_delete(self, tmp_path: Path) -> None:
        """Test deleting cache entry."""
        cache = core_cache.JsonCache(tmp_path / "cache")
        cache.set("key", "value")
        assert cache.delete("key") is True
        assert cache.get("key") is None
        assert cache.delete("key") is False  # Already deleted

    def test_json_cache_clear(self, tmp_path: Path) -> None:
        """Test clearing all entries."""
        cache = core_cache.JsonCache(tmp_path / "cache")
        cache.set("key1", "value1")
        cache.set("key2", "value2")
        cleared = cache.clear()
        assert cleared == 2
        assert cache.size() == 0

    def test_json_cache_cleanup_expired(self, tmp_path: Path) -> None:
        """Test cleanup of expired entries."""
        cache = core_cache.JsonCache(tmp_path / "cache", ttl_seconds=3600)
        cache.set("key1", "value1", ttl_seconds=0)  # Immediately expired
        cache.set("key2", "value2", ttl_seconds=0)  # Immediately expired
        assert cache.cleanup_expired() == 2
        assert cache.size() == 0

    def test_json_cache_size(self, tmp_path: Path) -> None:
        """Test size calculation."""
        cache = core_cache.JsonCache(tmp_path / "cache")
        assert cache.size() == 0
        cache.set("key1", "value1")
        cache.set("key2", "value2")
        assert cache.size() == 2

    def test_json_cache_stats(self, tmp_path: Path) -> None:
        """Test stats generation."""
        cache = core_cache.JsonCache(tmp_path / "cache")
        cache.set("key", "value")
        stats = cache.stats()
        assert "total_files" in stats  # Actual key name
        assert "valid_entries" in stats
        assert stats["total_files"] == 1

    def test_distinct_raw_keys_remain_independent(self, tmp_path: Path) -> None:
        cache = core_cache.JsonCache(tmp_path)
        keys = ["api/v1/sample", "apiv1sample", "APIv1sample", "a pi/v1/sample", "", "///", "default", "é", "e\u0301"]
        for index, key in enumerate(keys):
            cache.set(key, index)
        assert cache.size() == len(keys)
        assert cache.delete(keys[0])
        reopened = core_cache.JsonCache(tmp_path)
        assert reopened.get(keys[0]) is None
        for index, key in enumerate(keys[1:], start=1):
            assert reopened.get(key) == index

    def test_ambiguous_legacy_cache_is_not_used_or_deleted(self, tmp_path: Path) -> None:
        import json

        legacy = tmp_path / "apiv1sample.json"
        legacy.write_text(json.dumps(core_cache.CacheEntry("unknown").to_dict()))
        cache = core_cache.JsonCache(tmp_path)
        assert cache.get("api/v1/sample") is None
        assert cache.get("apiv1sample") is None
        assert not cache.delete("apiv1sample")
        assert legacy.exists()

    def test_json_cache_nested_key(self, tmp_path: Path) -> None:
        """Test nested key paths."""
        cache = core_cache.JsonCache(tmp_path / "cache")
        cache.set("path/to/key", {"nested": True})
        result = cache.get("path/to/key")
        assert result == {"nested": True}


class TestCacheHelperFunctions:
    """Tests for standalone cache functions."""

    def test_cache_json_roundtrip(self, tmp_path: Path) -> None:
        """Test cache_json and load_cached_json."""
        cache_dir = tmp_path / "cache"
        key = "example/key"
        data = {"v": 1, "items": [1, 2, 3]}
        core_cache.cache_json(cache_dir, key, data)
        loaded = core_cache.load_cached_json(cache_dir, key, ttl_seconds=3600)
        assert loaded == data

    def test_zero_ttl_default_and_functional_api(self, tmp_path: Path) -> None:
        cache = core_cache.JsonCache(tmp_path, ttl_seconds=0)
        cache.set("never", "value")
        assert cache.get("never", default="expired") == "expired"
        core_cache.cache_json(tmp_path, "instant", "value", ttl_seconds=0)
        assert core_cache.load_cached_json(tmp_path, "instant", ttl_seconds=3600) is None
        assert core_cache.load_cached_json(tmp_path, "instant") is None

    def test_load_cached_json_missing(self, tmp_path: Path) -> None:
        """Test loading missing key returns default."""
        cache_dir = tmp_path / "cache"
        loaded = core_cache.load_cached_json(cache_dir, "missing", default="default")
        assert loaded == "default"

    def test_load_cached_json_expired(self, tmp_path: Path) -> None:
        """Test loading expired key returns default."""
        cache_dir = tmp_path / "cache"
        core_cache.cache_json(cache_dir, "key", {"data": 1})
        loaded = core_cache.load_cached_json(cache_dir, "key", ttl_seconds=0)
        assert loaded is None

    def test_get_cache_info(self, tmp_path: Path) -> None:
        """Test get_cache_info function."""
        cache_dir = tmp_path / "cache"
        cache_dir.mkdir()
        (cache_dir / "file1.json").write_text('{"v":1}')
        (cache_dir / "file2.json").write_text('{"v":2}')

        info = core_cache.get_cache_info(cache_dir)
        assert info["total_files"] == 2  # Actual key name
        assert "exists" in info

    def test_clear_cache_dir(self, tmp_path: Path) -> None:
        """Test clearing cache directory."""
        cache_dir = tmp_path / "cache"
        cache_dir.mkdir()
        (cache_dir / "file1.json").write_text("{}")
        (cache_dir / "file2.json").write_text("{}")

        removed = core_cache.clear_cache_dir(cache_dir)
        assert removed == 2
        assert len(list(cache_dir.glob("*.json"))) == 0
