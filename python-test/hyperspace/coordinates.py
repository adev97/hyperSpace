"""Angles in degrees, measured with a shared zero and rotation convention."""
import numpy as np


def wrap_angle(angle):
    return (np.asarray(angle, dtype=float) + 180) % 360 - 180


def world_to_egocentric(world_deg, head_deg):
    return wrap_angle(np.asarray(world_deg, dtype=float) - np.asarray(head_deg, dtype=float))
