def vcf_line(chrom, pos, svlen, end=None):
    end = end if end is not None else pos + svlen
    return f"{chrom}\t{pos}\t.\t.\t<DEL>\t.\tPASS\tSVTYPE=DEL;SVLEN={svlen};END={end}\n"


def write_vcf(path, lines):
    path.write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" + "".join(lines)
    )
    return str(path)
