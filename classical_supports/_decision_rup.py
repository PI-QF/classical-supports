"""Monotone reverse unit-propagation checker for integer CNF clauses."""


class RupChecker:
    def __init__(self, variables):
        self.assignment = bytearray(variables + 1)  # 0 unset, 1 positive, 2 negative
        self.watched = {}
        self.trail = []
        self.conflict = False

    def _value(self, lit):
        value = self.assignment[abs(lit)]
        if not value:
            return 0
        return 1 if (value == 1) == (lit > 0) else -1

    def _assert(self, lit):
        value = self._value(lit)
        if value == 0:
            self.assignment[abs(lit)] = 1 if lit > 0 else 2
            self.trail.append(lit)
        return value >= 0

    def _propagate(self, mark):
        while mark < len(self.trail):
            false = -self.trail[mark]
            mark += 1
            queue = self.watched.get(false, [])
            i = 0
            while i < len(queue):
                clause = queue[i]
                if clause[0] != false:
                    clause[0], clause[1] = clause[1], clause[0]
                if self._value(clause[1]) > 0:
                    i += 1
                    continue
                replacement = next((j for j in range(2, len(clause))
                                    if self._value(clause[j]) >= 0), None)
                if replacement is None:
                    if not self._assert(clause[1]):
                        return False
                    i += 1
                else:
                    clause[0], clause[replacement] = clause[replacement], false
                    self.watched.setdefault(clause[0], []).append(clause)
                    queue[i] = queue[-1]
                    queue.pop()
        return True

    def add(self, literals):
        """Add an axiom or previously checked lemma at decision level zero."""
        if self.conflict:
            return
        clause = list(dict.fromkeys(literals))
        signs = set(clause)
        if any(-lit in signs or self._value(lit) > 0 for lit in clause):
            return
        clause = [lit for lit in clause if self._value(lit) == 0]
        if not clause:
            self.conflict = True
        elif len(clause) == 1:
            mark = len(self.trail)
            self._assert(clause[0])
            self.conflict = not self._propagate(mark)
        else:
            for lit in clause[:2]:
                self.watched.setdefault(lit, []).append(clause)

    def _probe(self, clause, find_variable):
        if self.conflict:
            return 0
        mark = len(self.trail)
        consistent = all(self._assert(-lit) for lit in clause) and self._propagate(mark)
        variable = 0
        if consistent:
            variable = self.assignment.find(0, 1) if find_variable else -1
        for lit in self.trail[mark:]:
            self.assignment[abs(lit)] = 0
        del self.trail[mark:]
        return variable

    def accepts(self, clause):
        """The negated lemma unit-propagates to a contradiction."""
        return self._probe(clause, False) == 0

    def split_variable(self, clause):
        """Return zero for conflict, -1 for a full model, else a free variable."""
        return self._probe(clause, True)


def split_proof(clauses, variables, maximum, *, check, limit_error):
    """Derive a RUP contradiction by complete branching over a finite CNF."""
    checker = RupChecker(variables)
    for clause in clauses:
        check()
        checker.add(clause)
    pending = [[]]
    reserved = 1  # Each pending clause must appear in this splitting proof.
    proof = []
    while pending:
        check()
        clause = pending[-1]
        variable = checker.split_variable(clause)
        if variable == -1:
            raise RuntimeError("proof reconstruction found a satisfying assignment")
        if variable == 0:
            maximum -= len(clause) + 1
            reserved -= len(clause) + 1
            if maximum < 0:
                raise limit_error()
            checker.add(clause)
            proof.append(pending.pop())
        else:
            # Refuting both children makes their parent a RUP consequence.
            reserved += 2 * (len(clause) + 2)
            if reserved > maximum:
                raise limit_error()
            pending.extend((clause + [variable], clause + [-variable]))
    return proof
