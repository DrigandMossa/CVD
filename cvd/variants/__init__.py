"""Variant (VCF) input and healthy-versus-tumor comparison."""

from .advice import variant_recommendations
from .compare import Comparison, Variant, compare, index_calls
from .report import variant_report, write_variant_files
from .vcf import Header, Record, looks_like_vcf, open_text, read_vcf

__all__ = ["Comparison", "Header", "Record", "Variant", "compare", "index_calls", "looks_like_vcf", "open_text",
           "read_vcf", "variant_recommendations", "variant_report", "write_variant_files"]
