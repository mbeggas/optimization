#!/usr/bin/env python3
"""Offline, deterministic device registration for Optimization 2026-2027.

Uses locally available hardware IDs, never prints or transmits raw identifiers.
Two codes:
  MACHINE: hardware only, for comparing registrations across students.
  STUDENT-MACHINE: student ID + machine code, for pairing student and device.

Not a secure authentication token: codes can be copied or forged. A hash of
low-entropy hardware identifiers is pseudonymous, not anonymous.
"""
import os
import hashlib
import json
import platform
import re
import subprocess
import uuid
from pathlib import Path

VERSION = "optimization-2026-2026-deterministic-v1"
INVALID = {
    "", "none", "unknown", "default string", "to be filled by o.e.m.",
    "system serial number", "not specified", "not available", "n/a",
    "00000000-0000-0000-0000-000000000000", "ffffffff-ffff-ffff-ffff-ffffffffffff",
}


def run_command(args):
    try:
        p = subprocess.run(args, text=True, capture_output=True,
                           timeout=6, check=False)
        return p.stdout.strip() if p.returncode == 0 else ""
    except (OSError, subprocess.TimeoutExpired):
        return ""


def clean(value):
    value = re.sub(r"\s+", " ", (value or "").strip()).upper()
    return "" if value.lower() in INVALID else value


def get_hardware():
    system = platform.system()
    board = ""
    system_uuid = ""
    if system == "Windows":
        raw = run_command([
            "powershell", "-NoProfile", "-NonInteractive", "-Command",
            "$b=Get-CimInstance Win32_BaseBoard; "
            "$p=Get-CimInstance Win32_ComputerSystemProduct; "
            "Write-Output $b.SerialNumber; Write-Output $p.UUID",
        ])
        lines = raw.splitlines()
        board = clean(lines[0]) if lines else ""
        system_uuid = clean(lines[1]) if len(lines) > 1 else ""
    elif system == "Linux":
        dmi = Path("/sys/class/dmi/id")
        for field, var in (("board_serial", "board"), ("product_uuid", "system_uuid")):
            try:
                value = clean((dmi / field).read_text(encoding="utf-8"))
            except (OSError, PermissionError):
                value = ""
            if var == "board":
                board = value
            else:
                system_uuid = value
    elif system == "Darwin":
        output = run_command(["ioreg", "-rd1", "-c", "IOPlatformExpertDevice"])
        for line in output.splitlines():
            if '"IOPlatformSerialNumber"' in line and "=" in line:
                board = clean(line.split("=", 1)[1].strip().strip('"'))
            elif '"IOPlatformUUID"' in line and "=" in line:
                system_uuid = clean(line.split("=", 1)[1].strip().strip('"'))
    node = uuid.getnode()
    # The multicast bit is set when uuid.getnode() generated a random node.
    mac = "" if ((node >> 40) & 1) else f"{node:012X}"
    return {"board": board, "system_uuid": system_uuid, "mac": mac}


def digest(label, payload):
    data = json.dumps({"version": VERSION, "purpose": label, "value": payload},
                      sort_keys=True, separators=(",", ":"), ensure_ascii=True)
    return hashlib.sha256(data.encode("utf-8")).hexdigest()[:32].upper()


def generate_codes(student_id, hardware):
    # Deliberately stable: no per-run random value or file-based installation key.
    # Use all available identifiers in a canonical structure.
    machine_code = "OPT26-M-" + digest("machine", hardware)
    student_machine_code = "OPT26-S-" + digest(
        "student-machine", {"student_id": student_id, "machine_code": machine_code}
    )
    return machine_code, student_machine_code


def ensure_local_environment():
    # Convenience check, not tamper-resistant. Students can modify Python code.
    if os.environ.get("COLAB_RELEASE_TAG") or os.environ.get("COLAB_GPU") or Path("/content").exists():
        raise SystemExit("Google Colab is not supported; run on your own local computer.")


def registration_field(student_id):
    ensure_local_environment()
    hw = get_hardware()
    if not any(hw.values()):
        raise RuntimeError("No usable hardware identifiers detected. Contact instructor.")
    machine, paired = generate_codes(str(student_id).strip(), hw)
    return machine + "|" + paired


def main():
    print("Optimization 2026-2027 — local device registration")
    print("Raw hardware identifiers stay on this computer.")
    print("A generated code is pseudonymous and can be copied; it is not proof of identity.\n")
    student_id = input("Student ID: ").strip()
    if not student_id:
        raise SystemExit("Student ID is required.")
    ensure_local_environment()
    hardware = get_hardware()
    if not any(hardware.values()):
        raise SystemExit("No usable hardware identifier was found; contact the instructor.")
    machine, combined = generate_codes(student_id, hardware)
    print("\nStudent ID:      ", student_id)
    print("Machine code:    ", machine)
    print("Student-machine: ", combined)
    print("Identifiers used: ", ", ".join(k for k,v in hardware.items() if v))
    if not (hardware['board'] or hardware['system_uuid']):
        print("WARNING: Only a MAC address was available; this marker is less reliable.")
    print("\nGENERATED CODE (copy the complete line into Google Form):")
    print(machine + "|" + combined)
    print("Submit this single field once in the course registration form.")
    print("Codes remain the same while the student ID and detected hardware values remain unchanged.")


if __name__ == "__main__":
    main()
