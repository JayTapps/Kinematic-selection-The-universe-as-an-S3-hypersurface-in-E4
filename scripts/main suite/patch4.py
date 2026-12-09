import io

p = 'mp4.md'
s = io.open(p, encoding='utf-8').read()
DASH = u'\u2014'


def rep(old, new, tag):
    global s
    n = s.count(old)
    assert n == 1, 'ANCHOR FAIL (%s): %d' % (tag, n)
    s = s.replace(old, new)
    print('ok: ' + tag)


rep(u'*Draft v1, July 2026.', u'*Draft v4, August 2026.', 'hdr')

rep(u'*On a general base, the drift-class lock is at*',
    u'*On a general base the drift-class removal occurs at*', 'EbetaLead')

rep(u'it is analytic and base-independent in form.*',
    u'it is analytic and base-independent in form, and is confirmed on three disjoint '
    u'non-round bases at every radius on the positive branch.*\n\n'
    u'*The multiplicity is family-dependent. Writing $\\beta = s\\,\\beta_{\\mathrm{pred}}$, '
    u'every component of the second-order residual is exactly quadratic in $s$ with a root '
    u'at $s = 1$, and:*\n'
    u'- *the two $(\\Lambda-2)$ families vanish there to **second** order, the quadratic '
    u'being $a(s-1)^2$ exactly;*\n'
    u'- *the $\\mathfrak D\\,T_{ab}$ family vanishes to **first** order only, so on a general '
    u'base the zero is **transversal** rather than tangential.*\n\n'
    u'*The three families vanish simultaneously at $s = 1$ and nowhere else: the second root '
    u'of the $\\mathfrak D$ family is not a root of the others, and is base-dependent, being '
    u'a function of neither $Q/P$ nor $\\Phi\'/A$ alone. On the round base $\\mathfrak D '
    u'\\equiv 0$, the third family is absent and every component acquires a double root; the '
    u'tangential behaviour is therefore a degeneracy of maximal symmetry, matching the '
    u'vanishing of the third family in Theorem D.*', 'Emult')

rep(u'and within the drift class the removal locks at a double root with amplitude '
    u'$\\beta = -\\Phi A^2\\lambda/\\Phi\'$, predicted analytically and confirmed on a '
    u'non-round base.',
    u'and within the drift class the removal occurs at the analytically predicted amplitude '
    u'$\\beta = -\\Phi A^2\\lambda/\\Phi\'$, confirmed on three disjoint non-round bases. The '
    u'residual is exactly quadratic in the drift scale and the three families vanish '
    u'simultaneously there and nowhere else; the $(\\Lambda-2)$ families vanish to second '
    u'order and the $\\mathfrak D$ family to first, so on a general base the zero is '
    u'transversal, the round base being the degenerate tangential case.', 'Ebullet')

rep(u'*Scope.* Second-order terms depending on $r$ alone never obstruct (they are '
    u'spherically symmetric, hence Codazzi at all orders); the drift matching degenerates '
    u'at $\\Phi\' = 0$;',
    u'*Scope.* Second-order terms depending on $r$ alone never obstruct, being spherically '
    u'symmetric and hence Codazzi at all orders; this is confirmed directly, the entire '
    u'quadratic being unchanged when the $O(\\varepsilon^2)$ lapse companion is rescaled or '
    u'set to zero. The drift matching degenerates at $\\Phi\' = 0$;', 'Escope')

rep(u'The general-base confirmation is on one base.',
    u'The general-base confirmation is on three bases and eight base' + DASH +
    u'radius pairs, at a single angular point and for the one harmonic at issue, $\\ell = 1$; '
    u'the angular structure is inferred from the $T_{ab}$ relation rather than sampled.',
    'Escope2')

rep(u'and within the natural drift class the second-order extension locks at a double root '
    u'with an explicitly predicted amplitude.',
    u'and within the natural drift class the second-order extension is removed at an '
    u'explicitly predicted amplitude, confirmed on three disjoint non-round bases, at which '
    u'the three families of the residual vanish simultaneously and nowhere else.', 'abs')

rep(u'2. A second non-round base for the drift-class lock of Theorem E (script prepared; '
    u'see assembly block).',
    u'2. A closed form for the second root of the $\\mathfrak D$ family in Theorem E, or a '
    u'proof that none exists in the base invariants. It is intrinsic ' + DASH + u' unchanged '
    u'under rescaling of the second-order lapse companion ' + DASH + u' but is a function of '
    u'neither $Q/P$ nor $\\Phi\'/A$ alone.', 'op2')

rep(u'| Theorem E components; pure $\\ell=2$; both removals; double root; general-base '
    u'$\\beta_{\\mathrm{pred}}$ |',
    u'| Theorem E components; pure $\\ell=2$; both removals; general-base '
    u'$\\beta_{\\mathrm{pred}}$ on three bases; family-dependent multiplicity; independence '
    u'of the second-order lapse companion |', 'vrow')

rep(u'1. **Second-base run for Theorem E** ' + DASH + u' the one substantive item.',
    u'1. **Second-base run for Theorem E ' + DASH + u' DONE, this item is discharged.** '
    u'Three bases (one with an even term in $\\Phi$, breaking the parity of the others; one '
    u'whose arithmetic lies in $\\mathbb Q(\\sqrt{161})$), eight on-branch base' + DASH +
    u'radius pairs, by exact rational $(\\varepsilon,x,u)$-jets expanded about a rational '
    u'point on the circle, which removes symbolic trigonometry entirely and runs in about a '
    u'second per evaluation. Outcome: $\\beta_{\\mathrm{pred}}$ confirmed; the quadratic '
    u'dependence verified rather than assumed; the multiplicity found to be family-dependent, '
    u'so earlier drafts\u2019 double-root language was a round-base artefact and is corrected '
    u'in Theorem E. Superseded text:', 'asm1')

io.open(p, 'w', encoding='utf-8').write(s)
print('PATCHED')
