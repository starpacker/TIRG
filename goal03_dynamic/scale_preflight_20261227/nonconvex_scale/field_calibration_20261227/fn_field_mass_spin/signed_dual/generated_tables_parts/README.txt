Verify each part: sha256sum -c PARTS.sha256
Reassemble: cat GENERATED_TABLES.tar.xz.part-* > GENERATED_TABLES.tar.xz
Verify exact archive: sha256sum -c FULL.sha256
