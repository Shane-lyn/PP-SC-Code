"""Explicit loading of user-supplied, already-keyed arrays (no scoring engine)."""
import json
import numpy as np
from .analysis import Study


def save_inputs(path, inputs):
    arrays = dict(calibration=inputs['calibration'])
    metadata = dict(pool_size=int(inputs['pool_size']),
                    scale_names=[s['name'] for s in inputs['scales']],
                    feature_decimals=inputs.get('feature_decimals'))
    for i,scale in enumerate(inputs['scales']):
        for field in ('indices','responses','threshold'):
            arrays[f'{field}_{i}'] = np.asarray(scale[field])
    for field in ('criterion_a','criterion_b','features'):
        if inputs.get(field) is not None:
            arrays[field] = np.asarray(inputs[field])
    arrays['metadata'] = np.array(json.dumps(metadata))
    np.savez_compressed(path,**arrays)


def load_inputs(path):
    with np.load(path,allow_pickle=False) as archive:
        metadata = json.loads(str(archive['metadata']))
        scales = []
        for i,name in enumerate(metadata['scale_names']):
            scale = dict(name=name)
            for field in ('indices','responses','threshold'):
                scale[field] = archive[f'{field}_{i}'].copy()
            scales.append(scale)
        inputs = dict(scales=scales,calibration=archive['calibration'].copy(),
                      pool_size=metadata['pool_size'],
                      feature_decimals=metadata.get('feature_decimals'))
        for field in ('criterion_a','criterion_b','features'):
            if field in archive:
                inputs[field] = archive[field].copy()
    return Study(**inputs)
