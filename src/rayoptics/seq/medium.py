#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright © 2017 Michael J. Hayford
""" Module building on :mod:`opticalglass` for RayOptics material support

.. Created on Fri Sep 15 17:06:17 2017

.. codeauthor: Michael J. Hayford
"""
import json
import difflib
import logging
from collections import defaultdict

from rayoptics.util.misc_math import isanumber

from opticalglass.glassfactory import og_glass_libs
from opticalglass import glassfactory as gfact
from opticalglass import opticalmedium as om
from opticalglass import modelglass as mg
from opticalglass import glasserror
from opticalglass import util as og_util

logger = logging.getLogger(__name__)

def init_glass_libs(og_glass_libs):
    og_priority_order = [
        'user',
        'xls',
        'agf',
        'rii-specs',
        'rii-organic',
        'rii-other',
        'rii-3d',
        ]
    og_glass_libs.search_order = og_priority_order
    og_glass_libs.active_cltns = og_priority_order

    xls_priority_order = ['Hoya', 'Ohara', 'Schott', 'CDGM', 'Hikari', 'Sumita']
    og_glass_libs['xls'].search_order = xls_priority_order

    agf_priority_order = [
    'hoya',
    'ohara',
    # 'schott glasses preferred and special June-2025-B',
    'schott',
    'misc',
    'cdgm',
    'hikari',
    'nikon',
    'sumita',
    'lzos',
    'lightpath',
    'corning',
    ]
    og_glass_libs['agf'].search_order = agf_priority_order
    og_glass_libs['agf'].active_cltns = agf_priority_order

    rii_specs_priority_order = [
    'SCHOTT-optical',
    'OHARA-optical',
    'HIKARI-optical',
    'CDGM-optical',
    'HOYA-optical',
    'SUMITA-optical',
    'LZOS-optical',
    ]
    og_glass_libs['rii-specs'].search_order = rii_specs_priority_order
    og_glass_libs['rii-specs'].active_cltns = rii_specs_priority_order

    og_glass_libs['rii-other'].active_cltns = (rii1:=['Commercial polymers', 
                                                      'Index matching liquids', 
                                                      'Immersion oils', 
                                                      'Optical adhesives', 
                                                      ])
    og_glass_libs['rii-other'].search_order = rii1 

    og_glass_libs['rii-organic'].active_cltns = ['Polymers',]
    og_glass_libs['rii-3d'].active_cltns = ['plastics',]

def glass_encode(n: float, v: float) -> str:
    return f'{int(1000*round((n - 1), 3)):3d}.{int(round(10*v, 3)):3d}'


def glass_decode(gc: float) -> tuple[float, float]:
    return round(1.0 + (int(gc)/1000), 3), round(100.0*(gc - int(gc)), 3)


def decode_medium(*inputs, print_errors=True, **kwargs) -> om.OpticalMedium:
    """ Input utility for parsing various forms of glass input. 

    The **inputs** can have several forms:
        
        - **refractive_index, v-number**: float -> :class:`~opticalglass.modelglass.ModelGlass`
        - **refractive_index** only: float -> :class:`~opticalglass.opticalmedium.ConstantIndex`
        - **glass_name, catalog_name** as 1 or 2 strings
        - an instance with a :meth:`~opticalglass.opticalmedium.OpticalMedium.rindex` attribute
        - **air**: str -> :class:`~opticalglass.opticalmedium.Air`
        - blank -> defaults to :class:`~opticalglass.opticalmedium.Air`

        If no catalog is provided, the gfact._cat_names list is passed to create_glass(). Note that create_glass() checks the custom glass registry before searching the catalog list.
    """
    if 'cat_list' in kwargs:
        cat = kwargs['cat_list']
    else:
        cat = None
    mat = None

    logger.debug(f"num inputs = {len(inputs)}, inputs[0] = {inputs[0]}, "
                  f"{type(inputs[0]).__name__}")
    if isanumber(inputs[0]):  # assume all args are numeric
        if len(inputs) == 1:
            if inputs[0] == 1.0:
                mat = om.Air()
            else:
                mat = om.ConstantIndex(inputs[0], f"n:{inputs[0]:.3f}")
        else:
            if inputs[0] == 1.0:
                mat = om.Air()
            elif inputs[1] == '':
                mat = om.ConstantIndex(inputs[0], f"n:{inputs[0]:.3f}")
            else:
                mat = mg.ModelGlass(inputs[0], inputs[1], '')

    elif isinstance(inputs[0], str):  # string args
        num_str_args = 0
        for tkn in inputs:
            if isinstance(tkn, str) and len(tkn) > 0:
                num_str_args += 1
        if num_str_args == 2:
            name, cat = inputs[0].strip(), inputs[1].strip()
        elif num_str_args == 1:
            if inputs[0].upper() == 'AIR':
                mat = om.Air()
            elif cat is not None:
                name = inputs[0].strip()
            elif ',' in inputs[0]:
                name, cat = inputs[0].split(',')
                name, cat = name.strip(), cat.strip()
            else:  # no catalog name
                name = inputs[0].strip()
                cat = None
        elif num_str_args == 0:
            mat = om.Air()

        if mat is None:
            try:
                mat = gfact.create_glass(name, cat)
            except glasserror.GlassNotFoundError as gerr:
                msg1 = f"{gerr.catalog} glass type {gerr.name} was not found."
                msg2 = "Replacing material with air."
                logger.info(msg1)
                logger.info(msg2)
                if print_errors:
                    print(msg1)
                    print(msg2)
                mat = om.Air()
    # glass instance args. if they respond to `rindex`, they're in
    elif hasattr(inputs[0], 'rindex'):
        mat = inputs[0]

    if mat:
        logger.info(f"mat = {mat.name()}, {mat.catalog_name()}, "
                    f"{type(mat).__name__}")
    return mat


# --- glass finder base class
class GlassHandlerBase():
    """Base class for glass matching capability.

    This class is used to match catalog glasses to input glass names. It is
    implemented as a class for ease of use by file importers. If the
    glass can be matched up with an existing :mod:`opticalglass` catalog, the
    glass is instantiated and entered into the model. Searching includes the 
    custom_glass_registry from the `opticalglass` package. If the glass cannot
    be found, a search for a .smx file of the same name as the model file is 
    made. If found, it is a JSON file with a dict that provides an eval() 
    string to create an instance to replace the missing glass name. If this 
    file isn't found, it is created and contains a JSON template of a dict that 
    has the missing glass names as keys; the values are the number of times the 
    glass occurs in the file. These values should be replaced with the desired
    eval() string to create a replacement glass.

    Subclasses, e.g. used for different importers, should implement a single
    method that can be called during the import process to return a glass
    instance given an input string.
    """

    def __init__(self, filename):
        self.glasses_not_found = defaultdict(int)
        self.track_contents = defaultdict(int)
        self.filename = None
        if filename:
            self.filename = filename.with_suffix('.smx')
            self.glasses_not_found = self.load_replacements(self.filename)
        self.no_replacements = not self.glasses_not_found
        self.custom_glass_registry = {key[0]: (key[1], value) 
                                      for key, value in gfact._custom_glass_registry.items()}

    def load_replacements(self, filename):
        glasses_not_found = defaultdict(int)
        if filename.exists():
            with filename.open('r') as file:
                glasses_not_found = json.load(file)
            for name, val in glasses_not_found.items():
                if len(val) == 2:  # call create_glass with name and catalog
                    gn, gc = val
                    mat = gfact.create_glass(gn, gc)
                else:  # eval code to create a new glass instance
                    mat = eval(val)
                gfact.register_glass(mat)
        return glasses_not_found

    def save_replacements(self):
        """If unfound glasses, write smx template file. """
        if self.track_contents['glass not found'] > 0:
            if self.glasses_not_found and self.filename:
                fname = self.filename.name.rsplit('.', 1)[0]
                fname += '_tmpl.smx'
                self.filename = self.filename.with_name(fname)
                with self.filename.open('w') as file:
                    json.dump(self.glasses_not_found, file)

    def find_glass(self, name, catalog, always=True) -> om.OpticalMedium|None:
        """ find `name` glass or a substitute or, if always is True, n=1.5 
        
        Include searching the custom_glass_registry from the 
        opticalglass package.
        """
        try:
            medium = gfact.create_glass(name, catalog)
        except glasserror.GlassNotFoundError:
            pass
        except glasserror.GlassCatalogNotFoundError:
            pass
        else:
            self.track_contents['glass found'] += 1
            return medium

        if self.no_replacements:
            # decode the input name
            inpt_gn_decode = og_util.decode_glass_name(name)
            # build an uppercase version for comparisons
            inpt_group_num = inpt_gn_decode.group_num
            glist = set()
            for glib in og_glass_libs:
                for gc in og_glass_libs[glib]:
                    for gn in og_glass_libs[glib][gc].keys():
                        gn_decode = og_util.decode_glass_name(gn)
                        group_num = gn_decode.group_num
                        if inpt_group_num == group_num:
                            glist.add((gn_decode, gn, gc, glib))
            medium = self.find_substitute_glass(name, glist)
            if medium is not None:
                self.track_contents['glass substituted'] += 1
                return medium

        else:  # create a new instance of the replacement glass
            if name in self.glasses_not_found:
                val = self.glasses_not_found[name]
                if len(val) == 2:  # call create_glass with name and catalog
                    gn, gc = val
                    medium = gfact.create_glass(gn, gc)
                else:  # eval code to create a new glass instance
                    medium = eval(self.glasses_not_found[name])
                gfact.register_glass(medium)
            else:
                medium = None

        if medium is None and always is True:
            self.track_contents['glass not found'] += 1
            medium = om.ConstantIndex(1.5, 'not '+name)

        return medium

    def find_6_digit_code(self, name) -> om.OpticalMedium|None:
        """ process `name` as a 6 digit glass code"""
        if isanumber(name):
            if len(name) == 6:
                # process as a 6 digit code, no decimal point
                nd = 1 + float(name[:3])/1000
                vd = float(name[3:])/10
                medium = mg.ModelGlass(nd, vd, name)
                self.track_contents['6 digit code'] += 1
                return medium
        else:
            return None

    def find_substitute_glass(self, name, subs_glasses) -> om.OpticalMedium|None:
        """Try to find a similar glass to ``name``.
        
        Args:
            name: the input glass name to be matched
            subs_glasses: a list of tuples of the form (gn_decode, gn, gc, glib) for glasses in the catalogs that have the same group_num as the input glass name. The gn_decode is the decoded glass name, gn is the glass name, gc is the glass catalog, and glib is the glass library.
            """

        if len(subs_glasses):
            possibilities = [gn for gn_decode, gn, gc, glib in subs_glasses]
            matches = difflib.get_close_matches(name, possibilities)
            if len(matches) > 0:
                gn = matches[0]
                gc = next((g[2] for g in subs_glasses if g[1] == gn), None)
            else:
                gn_decode, gn, gc, glib = subs_glasses[0]
            medium = gfact.create_glass(gn, gc)
            self.glasses_not_found[name] = gn, gc
            return medium
        else:
            return None
