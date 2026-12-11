#!/bin/bash
# Build the SolverStudio solver pack: a lean Linux root file system holding only what the app's Linux solvers need
# (OpenFOAM 13 + v2412, CalculiX, FEniCSx, LIGGGHTS, Yade, DualSPHysics, PySPH, Meep, NEC, GetDP, OpenMC, Geant4 ...).
# Run INSIDE the source WSL distro AS ROOT:   wsl -d Ubuntu -u root -- bash build_solverpack.sh <out.tar.xz>
# It only READS the source distro. Nothing personal goes in: no shell history, caches, run folders, logs, tokens,
# password hashes, ssh keys or machine id.
set -euo pipefail
OUT="$1"
U=rootuser
H=/home/$U
T=$(mktemp -d /tmp/sspack.XXXXXX)
trap 'rm -rf "$T"' EXIT
X="$T/exclude"

cat > "$X" <<'EOF'
./init
./lost+found
./snap
./root/*
./root/.[!.]*
./tmp/*
./tmp/.[!.]*
./mnt/*
./var/log/*
./var/cache/*
./var/tmp/*
./var/crash/*
./var/backups/*
./var/lib/apt/lists/*
./var/lib/systemd/random-seed
./etc/shadow
./etc/shadow-
./etc/gshadow-
./etc/passwd-
./etc/group-
./etc/wsl.conf
./etc/machine-id
./etc/hostname
./etc/ssh/ssh_host_*
./usr/share/doc/*
./usr/share/man/*
./usr/share/info/*
EOF

# ---- home folder: keep list, everything else is excluded
KEEP=" .bashrc .profile .bash_logout miniconda3 DualSPHysics opt .geant4_pybind nucdata .pysph "
for p in "$H"/* "$H"/.[!.]*; do
  b=$(basename "$p")
  case "$KEEP" in *" $b "*) ;; *) echo "./home/$U/$b" >> "$X" ;; esac
done
for d in /home/*; do [ "$d" = "$H" ] || echo ".$d" >> "$X"; done
cat >> "$X" <<EOF
./home/$U/miniconda3/pkgs/*
./home/$U/miniconda3/etc/aau_token
./home/$U/miniconda3/envs/*/etc/aau_token
./home/$U/miniconda3/envs/OpenPiscoBaseEnv
./home/$U/miniconda3/envs/precice
./home/$U/DualSPHysics/src
./home/$U/DualSPHysics/src_mphase
./home/$U/DualSPHysics/examples
./home/$U/DualSPHysics/doc
./home/$U/DualSPHysics/.git
./home/$U/nucdata/download.log
EOF
# nuclear data: the app's radiation study uses iron, lead, aluminium and water with photons only
N=$H/nucdata/endfb80/endf-b8.0-hdf5/endfb-viii.0-hdf5
echo ".$N/thermal/*" >> "$X"
for f in "$N"/neutron/*; do
  case "$(basename "$f")" in
    H[0-9]*.h5|O1[0-9].h5|Al2*.h5|Fe5[0-9].h5|Pb20[0-9].h5) ;;
    *) echo ".$f" >> "$X" ;;
  esac
done
find "$H/nucdata" -maxdepth 4 -mindepth 1 \( -name '*.tar*' -o -name '*.xz' -o -name '*.gz' \) -printf './%P\n' \
  | sed "s#^\./#./home/$U/nucdata/#" >> "$X"

# ---- replacement files (no password hashes; default user; no systemd needed for solvers)
mkdir -p "$T/add/ssadd/etc"
sed -E 's/^([^:]+):[^:]*:/\1:*:/' /etc/shadow > "$T/add/ssadd/etc/shadow"
chown root:shadow "$T/add/ssadd/etc/shadow"; chmod 640 "$T/add/ssadd/etc/shadow"
printf '[boot]\nsystemd=false\n\n[user]\ndefault=%s\n' "$U" > "$T/add/ssadd/etc/wsl.conf"
: > "$T/add/ssadd/etc/machine-id"
echo "solverstudio-pack $(date -u +%Y%m%d%H%M)" > "$T/add/ssadd/etc/solverstudio-pack"
chmod 644 "$T/add/ssadd/etc/wsl.conf" "$T/add/ssadd/etc/machine-id" "$T/add/ssadd/etc/solverstudio-pack"

echo "exclude rules: $(wc -l < "$X")"
# keep the Linux file cache from filling the PC's memory while 14 GB are read (the build was once stopped for that)
( while sleep 20; do sync; echo 1 > /proc/sys/vm/drop_caches; done ) &
DROP=$!
trap 'kill $DROP 2>/dev/null; rm -rf "$T"' EXIT
set +e
tar --numeric-owner --one-file-system --anchored --wildcards-match-slash -X "$X" --warning=no-file-ignored     --transform='s#^\./ssadd/#./#' -cf - -C / . -C "$T/add" ./ssadd/etc/shadow ./ssadd/etc/wsl.conf     ./ssadd/etc/machine-id ./ssadd/etc/solverstudio-pack 2> "$T/tar.err" | tee >(wc -c > "$T/raw")     | xz -T4 -6 > "$OUT.part"
ST=("${PIPESTATUS[@]}")
set -e
# tar status 1 = "a file changed while being read" (harmless here); 2 = real failure
if [ "${ST[0]}" -gt 1 ] || [ "${ST[2]}" -ne 0 ]; then echo "TAR/XZ FAILED ${ST[*]}"; tail -20 "$T/tar.err"; exit 1; fi
sleep 1
echo "tar warnings: $(wc -l < "$T/tar.err")"; head -15 "$T/tar.err"
mv -f "$OUT.part" "$OUT"
echo "raw bytes: $(cat "$T/raw")"
echo "packed bytes: $(stat -c %s "$OUT")"
sha256sum "$OUT" | cut -d' ' -f1 > "$OUT.sha256"
echo "sha256: $(cat "$OUT.sha256")"
echo DONE
