"""GLIBC version compatibility for DeepVariant <=1.6 prebuilt binaries.

The 1.4.0 and 1.3.0 release zipapps share one Bazel-built ``_message.so``
compiled on Ubuntu 20.04. Its only symbols above the Rocky 8 / glibc 2.28
baseline are four standard libm functions (pow/log/log2/exp) versioned
``GLIBC_2.29``; those functions are ABI-identical to the host's
``GLIBC_2.2.5`` versions. This rewrites the libm ``Verneed`` aux entry's name
and hash to ``GLIBC_2.2.5`` so the loader resolves them from the host libm.
"""
import os
import struct


def _u16(b, o):
    return struct.unpack_from("<H", b, o)[0]


def _u32(b, o):
    return struct.unpack_from("<I", b, o)[0]


def _u64(b, o):
    return struct.unpack_from("<Q", b, o)[0]


def patch_glibc229_libm(path):
    """Patch ``path`` in place. Returns True when a libm 2.29 need was rewritten."""
    try:
        data = bytearray(open(path, "rb").read())
        if len(data) < 64 or data[:4] != b"\x7fELF" or data[4] != 2:
            return False
        e_shoff = _u64(data, 0x28)
        e_shentsize = _u16(data, 0x3A)
        e_shnum = _u16(data, 0x3C)
        e_shstrndx = _u16(data, 0x3E)
        secs = []
        for i in range(e_shnum):
            o = e_shoff + i * e_shentsize
            secs.append({
                "name": _u32(data, o), "off": _u64(data, o + 0x18),
                "link": _u32(data, o + 0x28),
            })
        shstr = secs[e_shstrndx]
        named = {}
        for sec in secs:
            end = data.find(b"\0", shstr["off"] + sec["name"])
            named[data[shstr["off"] + sec["name"]:end].decode("ascii")] = sec
        if ".gnu.version_r" not in named or ".dynstr" not in named:
            return False
        dstr = named[".dynstr"]["off"]

        def cstr(off):
            end = data.find(b"\0", dstr + off)
            return data[dstr + off:end].decode("ascii")

        base = named[".gnu.version_r"]["off"]
        pos, changed = base, 0
        while True:
            _ver, cnt, vn_file, vn_aux, vn_next = struct.unpack_from("<HHIII", data, pos)
            if cstr(vn_file) == "libm.so.6":
                auxs, apos = [], pos + vn_aux
                for _ in range(cnt):
                    h, _fl, other, name, nxt = struct.unpack_from("<IHHII", data, apos)
                    auxs.append((apos, cstr(name), h))
                    if nxt == 0:
                        break
                    apos += nxt
                names = {name for _, name, _ in auxs}
                if "GLIBC_2.29" in names and "GLIBC_2.2.5" in names:
                    old = [a for a in auxs if a[1] == "GLIBC_2.29"][0]
                    new = [a for a in auxs if a[1] == "GLIBC_2.2.5"][0]
                    new_name = struct.unpack_from("<I", data, new[0] + 8)[0]
                    struct.pack_into("<I", data, old[0], new[2])        # vna_hash
                    struct.pack_into("<I", data, old[0] + 8, new_name)  # vna_name
                    changed += 1
            if vn_next == 0:
                break
            pos += vn_next
        if changed:
            # Extracted Bazel zip members are read-only; make the file
            # owner-writable before rewriting it in place (symlinks to it
            # keep pointing at the same patched target).
            os.chmod(path, os.stat(path).st_mode | 0o200)
            with open(path, "wb") as handle:
                handle.write(data)
        return changed > 0
    except Exception:
        return False
