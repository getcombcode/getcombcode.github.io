# Comb Code Python example: read a code from a photo.
# usage: python3 examples/read_photo.py photo.jpg
# Needs numpy and Pillow (pip install numpy pillow).
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'reader'))
from PIL import Image
import read

img = Image.open(sys.argv[1]).convert('RGBA')
result = read.read(img)
print(bytes(result['bytes']).decode('utf-8', 'replace'))
