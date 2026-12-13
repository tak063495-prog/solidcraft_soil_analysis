//! Export the exact reduced-to-nodal correspondence for the saved slope systems.
use soil_fem_3d::{
    boundary::{Constraint, Transform},
    mesh::Mesh,
};
use std::{
    env,
    fs::{File, read},
    path::Path,
};

fn main() {
    let args: Vec<_> = env::args_os().skip(1).collect();
    assert_eq!(args.len(), 2);
    let folder = Path::new(&args[0]);
    let mesh: Mesh = serde_json::from_slice(&read(folder.join("mesh.json")).unwrap()).unwrap();
    mesh.validate().unwrap();
    let case: serde_json::Value =
        serde_json::from_slice(&read(folder.join("case.json")).unwrap()).unwrap();
    assert_eq!(case["settings"]["kinematics"], "explicit");
    let constraints: Vec<Constraint> =
        serde_json::from_value(case["boundary"]["constraints"].clone()).unwrap();
    assert_eq!(constraints.len(), 3);
    assert_eq!(mesh.nodes.len(), 9963);
    assert_eq!(mesh.tetrahedra.len(), 4800);
    let t = Transform::new(&mesh, &constraints, vec![true; 4800]).unwrap();
    assert_eq!(t.count, 19320);
    assert!(t.offset.iter().all(|&x| x == 0.));
    assert!(t.active_nodes.iter().all(|&x| x));
    let probe: Vec<_> = (1..=t.count).map(|i| i as f64).collect();
    let x = t.expand(&probe);
    assert_eq!(t.maximum_constraint_error(&x), 0.);
    assert_eq!(t.reduce(&x), probe);
    let mut map = vec![None; t.count];
    for (i, row) in t.rows.iter().enumerate() {
        assert!(row.len() <= 1);
        if let Some(&(j, v)) = row.first() {
            assert_eq!(v.abs(), 1.);
            assert_eq!(x[i], v * probe[j]);
            assert!(map[j].replace((i / 3, i % 3, v)).is_none());
        }
    }
    assert!(map.iter().all(Option::is_some));
    serde_json::to_writer(File::create_new(&args[1]).unwrap(), &map).unwrap();
}
