"""Plugins of FEAB: every module here registers its features with `@feature` when imported (`feab.plugins.load`).

A plugin needs nothing else than its schema (fields with unit and help) and the stages it implements; this release
uses `discretize(ctx)` (see `feab.discrete.Context`).
"""
