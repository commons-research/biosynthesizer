# Biosynthesizer depiction

Generate skeletal drawings from SMILES in native Rust or WebAssembly. Atom indices match `smiles-rs`, so they can be shared with an attribution.

```rust
use biosynthesizer_depict::depict;

let drawing = depict("CCO")?;
assert_eq!(drawing.atoms()[2].element, "O");
assert!(drawing.atoms()[2].draw_label);
# Ok::<(), biosynthesizer_depict::DepictError>(())
```
