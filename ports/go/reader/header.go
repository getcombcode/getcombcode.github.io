package main

func maskBit(id, k int) int {
	x := uint32(k)*0x9E3779B1 + uint32(id+1)*0x85EBCA6B
	x ^= x >> 15
	x *= 0x2C1B3C6D
	x ^= x >> 12
	x *= 0x297A2D39
	x ^= x >> 15
	return int(x & 1)
}

func parity(bits []int) int {
	r := 0
	for _, b := range bits {
		r ^= b
	}
	return r
}

// unmaskStream negates the soft bits whose mask bit is set.
func unmaskStream(h Header, st []float32) []float32 {
	r := make([]float32, len(st))
	for i, v := range st {
		if maskBit(h.Mask, i) != 0 {
			r[i] = -v
		} else {
			r[i] = v
		}
	}
	return r
}

// parseHeader: soft bits (24) -> Header; negative = bit 1
func parseHeader(A []float32) (Header, error) {
	var h Header
	e := make([]int, len(A))
	for i, v := range A {
		if v < 0 {
			e[i] = 1
		}
	}
	t := 0
	r := func(n int) int {
		v := 0
		for ; n > 0; n-- {
			v = v<<1 | e[t]
			t++
		}
		return v
	}
	o := r(3)
	a := r(2)
	i := r(1)
	g := r(1)
	l := r(13)
	mk := r(3)
	par := r(1)
	if parity(e[:23]) != par || o > 5 {
		return h, nA("header", "Header checksum did not pass")
	}
	c, err := capacityOf(o, a, i)
	if err != nil || l > c.payload {
		return h, nA("header", "Invalid length")
	}
	return Header{o, a, i, g, l, mk}, nil
}
