#!/usr/bin/env python3
# -*- coding: utf-8 -*-
""" type hints for for vectors and matrices

These type hints are provided to ensure a consist convention of distinguishing between numpy arrays and array-like arrays.

2D, 3D and 4D cases are provided.

VecNd is used for coordinates
DirNd is used for vector directions, unit length
MatNd is a N x N matrix
TfmNd is used to package together a rotation matrix and translation vector

Ray3d, a tuple of a Vec3d and Dir3d is defined by a point on the ray and 
the ray direction.

A variation on the above naming is used for type aliases to the numpy ArrayLike type.
VNd is used for 1d vectors
MNd is an N x N matrix
TNd is used for rotation matrices and translation vectors

A D3d type alias is provided for 3d direction vectors.

The T*d type aliases are used to package together a rotation matrix and a translation vector. If the rotation matrix is None, then the transformation is a pure translation.

Created on Mon Jun  2 10:48:54 2025

.. codeauthor: Michael J. Hayford
"""
import numpy as np
import numpy.typing as npt
from typing import NamedTuple

type Vec2d = np.ndarray[tuple[int], np.dtype[np.float64]]
type Dir2d = np.ndarray[tuple[int], np.dtype[np.float64]]
type Mat2d = np.ndarray[tuple[int, int], np.dtype[np.float64]]
class Tfm2d(NamedTuple):
    """A 2d package of a rotation matrix and translation vector"""
    r: Mat2d | None
    t: Vec2d

type Vec3d = np.ndarray[tuple[int], np.dtype[np.float64]]
type Dir3d = np.ndarray[tuple[int], np.dtype[np.float64]]
type Mat3d = np.ndarray[tuple[int, int], np.dtype[np.float64]]
class Tfm3d(NamedTuple):
    """A 3d package of a rotation matrix and translation vector"""
    r: Mat3d | None
    t: Vec3d
class Ray3d(NamedTuple):
    """A ray defined by a point on the ray and the ray direction"""
    p: Vec3d
    d: Dir3d

type Vec4d = np.ndarray[tuple[int], np.dtype[np.float64]]
type Dir4d = np.ndarray[tuple[int], np.dtype[np.float64]]
type Mat4d = np.ndarray[tuple[int, int], np.dtype[np.float64]]
class Tfm4d(NamedTuple):
    """A 4d package of a rotation matrix and translation vector"""
    r: Mat4d | None
    t: Vec4d

type V2d = npt.ArrayLike
type M2d = npt.ArrayLike
class T2d(NamedTuple):
    r: M2d | None
    t: V2d

type V3d = npt.ArrayLike
type D3d = npt.ArrayLike
type M3d = npt.ArrayLike
class T3d(NamedTuple):
    r: M3d | None
    t: V3d

type V4d = npt.ArrayLike
type M4d = npt.ArrayLike
class T4d(NamedTuple):
    r: M4d | None
    t: V4d
