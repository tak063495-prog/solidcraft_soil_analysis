"""Bind the P20 section's material transport to one trial without patching globals."""

from copy import copy
from types import FunctionType, MethodType, SimpleNamespace

from entry import require


def observe(model, pending=None):
    """Return a per-trial view. The normal model is returned unchanged when disabled."""
    if pending is None:
        return model
    fn = model.evaluate.__func__
    env = fn.__globals__.copy()
    require(
        "subprocess" in fn.__code__.co_names and "run" in fn.__code__.co_names,
        "expected P20 material transport",
    )
    send = env["subprocess"].run

    def run(*args, **kwargs):
        first = pending.before_send(kwargs["input"])
        result = send(*args, **kwargs)
        if first:
            pending.after_send(result)
        return result

    # The historical Extended.evaluate is generated with its own globals.
    # Redirect only this method's subprocess.run, not other sections or trials.
    env["subprocess"] = SimpleNamespace(run=run)
    writer = FunctionType(
        fn.__code__, env, fn.__name__, fn.__defaults__, fn.__closure__
    )
    writer.__kwdefaults__ = fn.__kwdefaults__
    result = copy(model)
    result.evaluate = MethodType(writer, result)
    return result
