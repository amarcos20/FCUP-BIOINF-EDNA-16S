"""Converte a saída de "micromamba create --dry-run --json" num ficheiro explícito (URL#md5)."""
import json, sys

pkgs = json.load(sys.stdin)["actions"]["LINK"]
print("@EXPLICIT")
for p in pkgs:
    print(f"{p['url']}#{p['md5']}")
