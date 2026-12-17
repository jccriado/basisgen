try:
    import sympy as sp

except ImportError:

    class Empty:
        def __getattr__(self, _):
            raise Exception("SymPy is required for this operation")

    sp = Empty()
