"""Read the two run records of an output folder as strict JSON and check them against the contract.
schemas/envelope.v1.schema.json is a copy of the OpenScienceInfra schema."""
import json, os

import jsonschema

SCHEMA = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'schemas', 'envelope.v1.schema.json')))


def reject(token):
    raise AssertionError(f'{token} is not JSON')


def load(outdir, summary='summary.json'):
    s, e = (json.load(open(os.path.join(outdir, f)), parse_constant=reject) for f in (summary, 'run.osi.json'))
    jsonschema.Draft202012Validator(SCHEMA).validate(e)
    assert {'controls', 'qcChecks', 'metrics', 'figures', 'tables'} <= set(s)
    assert len(s['metrics']) == len(e['measurements']) > 0 or not s['metrics']
    for m in s['metrics']:
        assert m['claimType'] in ('verified', 'inferred', 'estimate')
        assert (m['value'] is None) == (m['status'] == 'refused') == bool(m['missing'])
        assert (m['bound'] is not None) == (m['status'] == 'bound')
    for name in s['sampleHandles'].values():        # names stay in the local summary
        assert name not in json.dumps(e, ensure_ascii=False), name
    return s, e
