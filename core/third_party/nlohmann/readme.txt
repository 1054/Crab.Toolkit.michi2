JSON for Modern C++ (nlohmann/json)
===================================

  json.hpp      the whole library in one header, as the release has it (single_include/nlohmann/json.hpp)
  LICENSE.MIT   its licence (MIT); the header has the Hedley macros of Evan Nemerson in it, under the same licence line

Where from
----------
  https://github.com/nlohmann/json , release 3.12.0 (10 April 2025), the file json.tar.xz of the release:
  https://github.com/nlohmann/json/releases/download/v3.12.0/json.tar.xz
  The version is in the header: NLOHMANN_JSON_VERSION_MAJOR 3, _MINOR 12, _PATCH 0.

Check
-----
  json.tar.xz                        114576 bytes   sha256 42f6e95cad6ec532fd372391373363b62a14af6d771056dbfc86160e6dfff7aa
  single_include/nlohmann/json.hpp   953436 bytes   sha256 aaf127c04cb31c406e5b04a63f1ae89369fccde6d8fa7cdda1ed4f32dfc5de63
  (the sizes are those the release names for the files)

  The header was had twice, by two routes -- the archive of the release, and
  single_include/nlohmann/json.hpp of the tag v3.12.0 as raw.githubusercontent.com
  gives it --, and the two are the same to the byte.

What it is for
--------------
  The command michi2-core run reads its run specification (JSON) and writes what it found with it.
  Only the program uses the header, not the library michi2_core.

It is not changed here.
