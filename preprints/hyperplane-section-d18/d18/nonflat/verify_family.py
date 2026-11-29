from family import controls18,verify_nonflat18
if not __debug__:
    raise RuntimeError('The interval proof requires assertions: run without -O.')
old,metric,Q=controls18()
verify_nonflat18(old,metric,Q)
print('PASS: continuous independent32-parameter family; no improved endpoint.')
