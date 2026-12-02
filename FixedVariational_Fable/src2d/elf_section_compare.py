"""Per-section sha256 comparison of two ELF files: elf_section_compare.py A B"""
import sys,struct,hashlib
def sections(p):
    b=open(p,'rb').read()
    shoff,=struct.unpack_from('<Q',b,0x28); shentsize,shnum,shstrndx=struct.unpack_from('<HHH',b,0x3A)
    hdr=[struct.unpack_from('<IIQQQQIIQQ',b,shoff+i*shentsize) for i in range(shnum)]
    so=hdr[shstrndx][4]
    out={}
    for h in hdr:
        name=b[so+h[0]:b.index(b'\0',so+h[0])].decode()
        data=b'' if h[1]==8 else b[h[4]:h[4]+h[5]]
        out[name]=(h[5],hashlib.sha256(data).hexdigest()[:12])
    return out
a,b=sections(sys.argv[1]),sections(sys.argv[2])
for k in a:
    print(f"{k:28s} {'same' if a[k]==b.get(k) else 'DIFF'} {a[k]} {b.get(k)}")
