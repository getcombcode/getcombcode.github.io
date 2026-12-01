# Comb Code Python example: encode a text payload to a PNG, decode it back.
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import prism

text = 'Hello from Comb Code'

# Encode: automatic size, 20% repair data, color mode, 12 px per cell unit.
png, _ = prism.encodePNG(text.encode('utf-8'), r=12)
with open('hello.png', 'wb') as f:
    f.write(png)
print('encoded', len(text), 'bytes -> hello.png')

# Decode it back. The payload is only returned when its CRC-32 passes.
payload, info = prism.decodePNG(png)
decoded = payload.decode('utf-8')
print('decoded', len(decoded), 'bytes:', decoded)
print('round-trip', 'OK' if decoded == text else 'MISMATCH')
sys.exit(0 if decoded == text else 1)
