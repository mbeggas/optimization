"""Student-side local submission. Requires `requests` and device_registration.py."""
import json
from pathlib import Path
import platform
import requests
from device_registration import generate_codes, get_hardware, ensure_local_environment

LAB_ID = 'GD_LINESEARCH_LAB1_2026_2027'

def submit_answers(student_id, token, answers, measurements, endpoint, timeout=35):
    ensure_local_environment()
    if not endpoint.startswith('https://script.google.com/macros/s/') or '/exec' not in endpoint:
        raise ValueError('Instructor must configure the deployed Apps Script /exec URL.')
    if not str(student_id).strip() or not token.strip():
        raise ValueError('Student ID and emailed token are required.')
    hardware = get_hardware()
    if not any(hardware.values()):
        raise RuntimeError('No stable machine identifiers detected. Contact instructor.')
    machine, paired = generate_codes(str(student_id).strip(), hardware)
    payload = {'lab_id': LAB_ID, 'student_id': str(student_id).strip(),
               'token': token.strip(), 'machine_code': machine,
               'student_machine_code': paired, 'os': platform.system(),
               'answers': answers, 'measurements': measurements}
    try:
        r = requests.post(endpoint, data=json.dumps(payload, ensure_ascii=False).encode('utf-8'),
                          headers={'Content-Type': 'text/plain;charset=utf-8'}, timeout=timeout)
        r.raise_for_status()
        data = r.json()
    except (requests.RequestException, ValueError) as exc:
        raise RuntimeError(f'Unable to confirm submission: {exc}. Check your connection and contact the instructor before retrying.') from exc
    if not data.get('ok'):
        raise RuntimeError(f"Submission rejected: {data.get('code','ERROR')} — {data.get('message','Unspecified error')}")
    return data
