#!/usr/bin/env bash
# Packs the release binary into an rpm and a deb, laid out as the 0.1.0 packages were: the binary in
# /usr/bin, an application entry and icons in /usr/share, and the license texts in /usr/lib/Rashevsky.
# The binary opens WebKitGTK when its window opens instead of linking it, so the packages name it.
#
# Usage: package.sh [output folder]. Build first with
#   cargo build --release --manifest-path desktop/src-tauri/Cargo.toml
# Needs dpkg-deb and rpmbuild.
set -euo pipefail

desktop="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
root="$(cd -- "$desktop/.." && pwd)"
crate="$desktop/src-tauri"
binary="${CARGO_TARGET_DIR:-$crate/target}/release/rashevsky-desktop"
out="$(mkdir -p "${1:-$desktop/dist}" && cd -- "${1:-$desktop/dist}" && pwd)"
version="$(sed -n 's/^version = "\(.*\)"$/\1/p' "$crate/Cargo.toml" | head -n 1)"
summary="Genome-scale and kinetic metabolic modelling"
description="Flux balance, knockout screens, flux sampling, thermodynamics, kinetic simulation and metabolic control analysis on SBML models."

[[ -x "$binary" ]] || { echo "$binary is missing; build it first" >&2; exit 1; }

work="$(mktemp -d --tmpdir="${TMPDIR:-/tmp}" rashevsky-package.XXXXXX)"
trap 'rm -r -- "$work"' EXIT
tree="$work/tree"

install -D -m 755 "$binary" "$tree/usr/bin/rashevsky-desktop"
for size in 32 128 256 512; do
  install -D -m 644 "$crate/icons/icon-$size.png" "$tree/usr/share/icons/hicolor/${size}x${size}/apps/rashevsky-desktop.png"
done
install -D -m 644 /dev/stdin "$tree/usr/share/applications/Rashevsky.desktop" <<DESKTOP
[Desktop Entry]
Categories=Education;
Comment=$summary
Exec=rashevsky-desktop
StartupWMClass=rashevsky-desktop
Icon=rashevsky-desktop
Name=Rashevsky
Terminal=false
Type=Application
DESKTOP
lib="$tree/usr/lib/Rashevsky"
install -D -m 644 "$root/LICENSE" "$lib/LICENSE"
install -m 644 "$root/THIRD-PARTY-NOTICES.md" "$lib/THIRD-PARTY-NOTICES.md"
install -m 644 "$root/models/teusink/NOTICE" "$lib/NOTICE-teusink.txt"
install -m 644 "$root/data/thermo/NOTICE" "$lib/NOTICE-thermo.txt"
install -m 644 "$root/data/biochemistry/NOTICE" "$lib/NOTICE-biochemistry.txt"
install -m 644 "$root/models/ich360/NOTICE" "$lib/NOTICE-iCH360.txt"

# deb
deb="$work/deb"
cp -a "$tree" "$deb"
mkdir -p "$deb/DEBIAN"
(cd "$deb" && find usr -type f -print0 | sort -z | xargs -0 md5sum > DEBIAN/md5sums)
cat > "$deb/DEBIAN/control" <<CONTROL
Package: rashevsky
Version: $version
Architecture: amd64
Installed-Size: $(du -sk "$tree" | cut -f1)
Maintainer: Draconitic Labs
Priority: optional
Depends: libwebkit2gtk-4.1-0, libgtk-3-0
Description: $summary
 $description
CONTROL
dpkg-deb --root-owner-group --build "$deb" "$out/rashevsky_${version}_amd64.deb" >/dev/null

# rpm
cat > "$work/rashevsky.spec" <<SPEC
Name: rashevsky
Version: $version
Release: 1
Summary: $summary
License: MIT
BuildArch: x86_64
Requires: libwebkit2gtk-4.1.so.0()(64bit)
Requires: libgtk-3.so.0()(64bit)
%global debug_package %{nil}
%global __os_install_post %{nil}

%description
$description

%install
cp -a "$tree/." %{buildroot}/

%files
/usr/bin/rashevsky-desktop
/usr/lib/Rashevsky
/usr/share/applications/Rashevsky.desktop
/usr/share/icons/hicolor/*/apps/rashevsky-desktop.png
SPEC
rpmbuild -bb --quiet --define "source_date_epoch_from_changelog 0" --define "_topdir $work/rpm" --define "_rpmdir $out" --define "_build_name_fmt %%{NAME}-%%{VERSION}-%%{RELEASE}.%%{ARCH}.rpm" "$work/rashevsky.spec"

ls -1 "$out"/rashevsky*"$version"*
