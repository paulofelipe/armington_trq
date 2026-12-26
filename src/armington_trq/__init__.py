"""Armington model with tariff-rate quotas (TRQ), solved as an MCP."""

from .model import ArmingtonTRQ, PathMCP

__all__ = ["ArmingtonTRQ", "PathMCP"]
