"""Exact rational decimal I/O without changing Python's global digit limit.
Large integer text is converted in <=9-digit chunks; no floating-point step.
"""
from fractions import Fraction

def integer_text(n):
    try:return str(n)
    except ValueError:
        sign='-' if n<0 else '';n=abs(n);chunks=[]
        while n:n,c=divmod(n,10**9);chunks.append(c)
        if not chunks:return '0'
        return sign+str(chunks[-1])+''.join(f'{x:09d}' for x in reversed(chunks[:-1]))

def integer_parse(s):
    s=s.strip();sign=1
    if s.startswith(('+','-')):
        if s[0]=='-':sign=-1
        s=s[1:]
    if not s or any(c<'0' or c>'9' for c in s):raise ValueError('expected an integer')
    value=0
    for i in range(0,len(s),9):
        part=s[i:i+9];value=value*10**len(part)+int(part)
    return sign*value

def rational_parse(value):
    if not isinstance(value,str):return Fraction(value)
    value=value.strip()
    if '/' in value:
        a,b=value.split('/');return Fraction(integer_parse(a),integer_parse(b))
    if value.lstrip('+-').isdigit():return Fraction(integer_parse(value))
    return Fraction(value)

def rational_text(value):
    value=Fraction(value)
    n=integer_text(value.numerator)
    return n if value.denominator==1 else n+'/'+integer_text(value.denominator)
