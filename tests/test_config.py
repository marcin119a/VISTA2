"""Tests for vista.config: profile model, validation and TOML loading."""

import pytest

from vista.config import Caller, ConfigError, Profile, load_profile, parse_profile


def write_profile(tmp_path, text):
    path = tmp_path / "profile.toml"
    path.write_text(text)
    return path


# --- bundled profiles --------------------------------------------------------


@pytest.mark.parametrize(
    "name, expected",
    [
        ("human", ["octopus", "manta", "delly", "genomestrip"]),
        ("mouse", ["lumpy", "manta", "clever", "popdel"]),
    ],
)
def test_bundled_profiles_keep_the_legacy_caller_order(name, expected):
    assert list(load_profile(name).caller_names) == expected


def test_bundled_profile_ranges_match_the_legacy_bins():
    ranges = [(c.min_svlen, c.max_svlen) for c in load_profile("human").callers]
    assert ranges == [(50, 100), (100, 500), (500, 1000), (1000, None)]


def test_every_length_belongs_to_at_most_one_caller_in_bundled_profiles():
    for name in ("human", "mouse"):
        profile = load_profile(name)
        for svlen in range(0, 3000):
            assert sum(c.accepts(svlen) for c in profile.callers) <= 1, (name, svlen)


# --- Caller.accepts ----------------------------------------------------------


def test_range_is_inclusive_at_min_and_exclusive_at_max():
    caller = Caller("x", min_svlen=100, max_svlen=500)
    assert [caller.accepts(n) for n in (99, 100, 499, 500)] == [False, True, True, False]


def test_open_ended_range_accepts_everything_above_min():
    assert Caller("x", min_svlen=1000).accepts(10**9)


def test_negative_svlen_is_rejected_unless_abs_svlen_is_set():
    assert not Caller("x", min_svlen=50).accepts(-60)
    assert Caller("x", min_svlen=50, abs_svlen=True).accepts(-60)


# --- validation --------------------------------------------------------------


def test_overlapping_ranges_are_rejected():
    callers = (Caller("a", 0, 100), Caller("b", 99, 200))
    with pytest.raises(ConfigError, match="overlap"):
        Profile("p", callers)


def test_touching_ranges_are_allowed():
    Profile("p", (Caller("a", 0, 100), Caller("b", 100, 200)))


def test_duplicate_caller_names_are_rejected():
    with pytest.raises(ConfigError, match="duplicate caller 'a'"):
        Profile("p", (Caller("a", 0, 10), Caller("a", 10, 20)))


def test_profile_without_callers_is_rejected():
    with pytest.raises(ConfigError, match="no callers"):
        Profile("p", ())


def test_empty_range_is_rejected():
    with pytest.raises(ConfigError, match="max_svlen"):
        Caller("a", min_svlen=100, max_svlen=100)


# --- TOML loading ------------------------------------------------------------


def test_load_profile_from_file(tmp_path):
    path = write_profile(
        tmp_path,
        """
name = "custom"
chromosomes = [1, 2, "X"]

[[callers]]
name = "gridss"
min_svlen = 30
max_svlen = 300
svlen_field = "SVINSLEN"
abs_svlen = true

[[callers]]
name = "sniffles"
min_svlen = 300
""",
    )
    profile = load_profile(path)
    assert profile.name == "custom"
    assert profile.chromosomes == ("1", "2", "X")
    assert profile.callers[0] == Caller("gridss", 30, 300, "SVINSLEN", True)
    assert profile.callers[1].max_svlen is None


def test_unknown_keys_are_rejected_instead_of_silently_ignored(tmp_path):
    path = write_profile(
        tmp_path,
        'name = "p"\n[[callers]]\nname = "a"\nmax_svlenn = 5\n',
    )
    with pytest.raises(ConfigError, match="max_svlenn"):
        load_profile(path)


def test_missing_profile_lists_the_bundled_ones():
    with pytest.raises(ConfigError, match="human, mouse"):
        load_profile("does-not-exist")


def test_invalid_toml_is_reported_with_the_file_name(tmp_path):
    path = write_profile(tmp_path, "name = = oops")
    with pytest.raises(ConfigError, match="invalid TOML"):
        load_profile(path)


def test_parse_profile_requires_a_name():
    with pytest.raises(ConfigError, match="missing 'name'"):
        parse_profile({"callers": [{"name": "a"}]})
