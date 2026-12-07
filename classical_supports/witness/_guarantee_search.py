"""Find candidate response tables for the restricted LP by bounded local search."""

from ..decision import _tick


class ResponseSearch:
    """Pack finite response digits into one machine word to score many tables."""

    @classmethod
    def build(cls, model, matrix_limit, deadline, np):
        # The search is optional. Exact separation also handles larger tables.
        widths = [(c - 1).bit_length() for c in model.radices]
        placements = len(model.worlds) * len(model.forbidden)
        if (not widths or sum(widths) > 62 or not placements or
                placements * len(model.grid.case.cards) > min(matrix_limit, 250_000)):
            return None
        sizes = dict(zip(model.free, widths, strict=True))
        bits = 0
        shifts = {}
        for pos in reversed(model.free):
            shifts[pos] = bits
            bits += sizes[pos]

        masks, values, rows = [], [], []
        for world, offset in model.worlds:
            _tick(deadline)
            for j, event in enumerate(model.forbidden):
                mask = value = 0
                for v, outcome in enumerate(event):
                    # Given the complete event, the values of the observed
                    # parents select a definite response slot, even with arrows.
                    pos = model.offsets[v] + model.grid.slot(v, world, event)
                    if pos in shifts:
                        mask |= ((1 << sizes[pos]) - 1) << shifts[pos]
                        value |= outcome << shifts[pos]
                    elif model.base[pos] != outcome:
                        break
                else:
                    masks.append(mask)
                    values.append(value)
                    rows.append(offset + j)
        if not masks:
            return None
        # One scoring chunk contains at most a million table/placement pairs.
        chunk = min(matrix_limit, 1_000_000) // len(masks)
        if chunk < max(2, len(widths)):
            return None
        return cls(np, model, [shifts[pos] for pos in model.free], masks, values, rows, chunk)

    def __init__(self, np, model, shifts, masks, values, rows, chunk):
        self.np = np
        self.rng = np.random.default_rng(501)
        self.model = model
        self.shifts = np.array(shifts, dtype=np.int64)
        self.masks = np.array(masks, dtype=np.int64)
        self.values = np.array(values, dtype=np.int64)
        self.rows = np.array(rows)
        self.chunk = chunk
        self.cards = np.asarray(model.radices, dtype=np.int64)
        self.steps = np.left_shift(1, self.shifts)
        self.field_masks = np.array([(1 << (c-1).bit_length()) - 1 for c in model.radices])
        self.binary = all(c == 2 for c in model.radices)

    def _initial(self, size):
        codes = self.rng.integers(0, self.model.table_count, size, dtype=self.np.int64)
        if self.binary:
            return codes
        words = self.np.zeros_like(codes)
        for shift, card in zip(self.shifts[::-1], self.cards[::-1], strict=True):
            codes, digits = self.np.divmod(codes, card)
            words |= digits << shift
        return words

    def _table_id(self, word):
        if self.binary:
            return int(word)
        result = 0
        for shift, mask, card in zip(self.shifts, self.field_masks, self.cards, strict=True):
            result = result * int(card) + (int(word) >> int(shift) & int(mask))
        return result

    def _neighbors(self, words):
        if self.binary:
            return words[:, None] ^ self.steps
        digits = (words[:, None] >> self.shifts) & self.field_masks
        # Replace each digit in turn by its cyclic successor.
        return words[:, None] + self.np.where(digits+1 == self.cards, 1-self.cards, 1) * self.steps

    def _scores(self, words, weights, deadline):
        np = self.np
        scores = np.empty(len(words), dtype=float)
        for start in range(0, len(words), self.chunk):
            _tick(deadline)
            batch = words[start:start+self.chunk]
            hits = (batch[:, None] & self.masks) == self.values
            scores[start:start+len(batch)] = np.einsum('ij,j->i', hits, weights)
        return scores

    def underpriced(self, charges, floor, deadline):
        """Return table IDs only. The master reconstructs each true count row."""
        np = self.np
        weights = (charges / self.model.multiplicity)[self.rows]
        sample = self._initial(min(4096, self.chunk))
        order = self._scores(sample, weights, deadline).argsort()
        half = min(32, len(order)//2)
        words = sample[np.r_[order[:half], order[-half:]]]
        scores = self._scores(words, weights, deadline)
        for _ in range(40):
            neighbors = self._neighbors(words)
            costs = self._scores(neighbors.ravel(), weights, deadline).reshape(neighbors.shape)
            cheapest = costs.argmin(axis=1)
            index = np.arange(len(words))
            lower = costs[index, cheapest] < scores - 1e-12
            if not lower.any():
                break
            words[lower] = neighbors[index, cheapest][lower]
            scores[lower] = costs[index, cheapest][lower]
        return [self._table_id(word) for word in np.unique(words[scores < floor - 1e-9])]
