//! Vérification du solveur de Riemann de Saint-Venant (`riem_sw`).
//!
//! Le profil échantillonné doit être une solution autosimilaire du problème de
//! Riemann : champs lointains égaux aux données initiales, relations de
//! Rankine--Hugoniot à chaque choc, et une discontinuité de contact en `xi = u*`
//! qui ne porte que la vitesse transversale `v` (elle doit donc être invisible
//! sur `h` et `hu`, et faire sauter `v` de `vl` à `vr`).

use rsriem::{bal2prim_sw, prim2bal_sw, riem_sw, ShallowWater};

const G: f64 = 9.81;

fn flux(w: [f64; 3]) -> [f64; 3] {
    let (h, hu, hv) = (w[0], w[1], w[2]);
    let u = hu / h;
    [hu, hu * u + 0.5 * G * h * h, hv * u]
}

/// Vérifie `sigma * (wl - wr) = f(wl) - f(wr)` composante par composante.
fn assert_rankine_hugoniot(sigma: f64, wl: [f64; 3], wr: [f64; 3], what: &str) {
    let fl = flux(wl);
    let fr = flux(wr);
    for k in 0..3 {
        let lhs = sigma * (wl[k] - wr[k]);
        let rhs = fl[k] - fr[k];
        let err = (lhs - rhs).abs() / (1. + fl[k].abs() + fr[k].abs());
        assert!(
            err < 1e-10,
            "{what}, composante {k} : sigma*(wl-wr)={lhs} mais f(wl)-f(wr)={rhs}"
        );
    }
}

fn assert_proche(a: f64, b: f64, tol: f64, what: &str) {
    assert!((a - b).abs() < tol, "{what} : {a} != {b} (tol {tol})");
}

#[test]
fn riem_sw_est_une_solution_autosimilaire() {
    let prm = ShallowWater::new(G);
    let (hl, ul, vl) = (1.0, 1.0, -1.0);
    let (hr, ur, vr) = (0.5, -1.0, 1.0);
    let wl = prim2bal_sw([hl, ul, vl], &prm);
    let wr = prim2bal_sw([hr, ur, vr], &prm);

    // 1. champs lointains : au-delà des ondes, on retrouve les données initiales
    for xi in [-50., -10., -5.] {
        assert_eq!(riem_sw(wl, wr, xi, &prm), wl, "champ lointain gauche en xi={xi}");
    }
    for xi in [4., 10., 50.] {
        assert_eq!(riem_sw(wl, wr, xi, &prm), wr, "champ lointain droit en xi={xi}");
    }

    // 2. balayage fin de xi : les seules discontinuités de (h, hu) sont les chocs
    let (a, b, n) = (-5.0_f64, 5.0_f64, 200_000_usize);
    let dx = (b - a) / n as f64;
    let mut sauts_h: Vec<f64> = Vec::new();
    let mut contact: Option<f64> = None;
    let mut prec = bal2prim_sw(riem_sw(wl, wr, a, &prm), &prm);
    for i in 1..=n {
        let xi = a + i as f64 * dx;
        let y = bal2prim_sw(riem_sw(wl, wr, xi, &prm), &prm);
        if (prec[0] - y[0]).abs() > 1e-8 || (prec[1] - y[1]).abs() > 1e-8 {
            sauts_h.push(xi - dx / 2.);
        }
        if (prec[2] - y[2]).abs() > 1e-8 && contact.is_none() {
            contact = Some(xi - dx / 2.);
        }
        prec = y;
    }

    // 3. le contact est en xi = u*, et n'apparaît que sur v
    let xic = contact.expect("aucun contact détecté sur v");
    let gauche = bal2prim_sw(riem_sw(wl, wr, xic - 1e-4, &prm), &prm);
    let droite = bal2prim_sw(riem_sw(wl, wr, xic + 1e-4, &prm), &prm);
    let (hs, ustar) = (gauche[0], gauche[1]);
    assert_proche(gauche[0], droite[0], 1e-9, "h doit être continu au contact");
    assert_proche(gauche[1], droite[1], 1e-9, "u doit être continu au contact");
    assert_proche(gauche[2], vl, 1e-12, "v doit valoir vl à gauche du contact");
    assert_proche(droite[2], vr, 1e-12, "v doit valoir vr à droite du contact");
    assert_proche(ustar, xic, 1e-3, "le contact doit être en xi = u*");

    // le contact est une onde de contact : v saute, (h, hu) non
    assert_eq!(
        sauts_h.len(),
        2,
        "on attend exactement deux chocs, trouvés : {sauts_h:?}"
    );
    let etat_g = [hs, hs * ustar, hs * vl];
    let etat_d = [hs, hs * ustar, hs * vr];
    assert_rankine_hugoniot(ustar, etat_g, etat_d, "contact");

    // 4. les deux chocs sont aux vitesses théoriques et vérifient Rankine-Hugoniot
    assert!(hs >= hl, "1-onde : on attend un choc dans ce test");
    let sigma1 = ul - (G * hs * (hs + hl) / (2. * hl)).sqrt();
    assert_rankine_hugoniot(sigma1, wl, etat_g, "1-choc");
    assert_proche(sauts_h[0], sigma1, 1e-3, "position du 1-choc");
    assert_proche(
        riem_sw(wl, wr, sigma1 - 1e-4, &prm)[0],
        hl,
        1e-6,
        "h = hl juste avant le 1-choc",
    );
    assert_proche(
        riem_sw(wl, wr, sigma1 + 1e-4, &prm)[0],
        hs,
        1e-6,
        "h = h* juste après le 1-choc",
    );

    assert!(hs >= hr, "3-onde : on attend un choc dans ce test");
    let sigma3 = ur + (G * hs * (hs + hr) / (2. * hr)).sqrt();
    assert_rankine_hugoniot(sigma3, etat_d, wr, "3-choc");
    assert_proche(sauts_h[1], sigma3, 1e-3, "position du 3-choc");

    // 5. h* est bien le zéro de k : les deux courbes d'onde donnent le même u*
    assert_proche(
        ul - ustar,
        (hs - hl) * (G * (hl + hs) / (2. * hl * hs)).sqrt(),
        1e-9,
        "courbe d'onde gauche",
    );
    assert_proche(
        ustar - ur,
        (hs - hr) * (G * (hr + hs) / (2. * hr * hs)).sqrt(),
        1e-9,
        "courbe d'onde droite",
    );
}

#[test]
fn riem_sw_traite_le_vide() {
    // crit = ul - ur + 2 sqrt(g hl) + 2 sqrt(g hr) < 0 : les deux détentes se
    // croisent et un lit sec (h = 0) apparaît sur [ul + 2 cl, ur - 2 cr]
    let prm = ShallowWater::new(G);
    let (hl, ul, vl) = (0.1, -4.0, -1.0);
    let (hr, ur, vr) = (0.1, 4.0, 1.0);
    let cl = (G * hl).sqrt();
    let cr = (G * hr).sqrt();
    assert!(
        ul - ur + 2. * cl + 2. * cr < 0.,
        "cette donnée doit effectivement produire du vide"
    );
    let wl = prim2bal_sw([hl, ul, vl], &prm);
    let wr = prim2bal_sw([hr, ur, vr], &prm);
    let bord_gauche = ul + 2. * cl; // fin de la détente gauche, h = 0
    let bord_droit = ur - 2. * cr; // début de la détente droite, h = 0
    assert!(bord_gauche < bord_droit);

    // champs lointains
    assert_eq!(riem_sw(wl, wr, -20., &prm), wl, "champ lointain gauche");
    assert_eq!(riem_sw(wl, wr, 20., &prm), wr, "champ lointain droit");

    // lit sec : h = 0 et quantité de mouvement nulle sur tout l'intervalle
    for i in 0..=20 {
        let xi = bord_gauche + (bord_droit - bord_gauche) * i as f64 / 20.;
        assert_eq!(riem_sw(wl, wr, xi, &prm), [0., 0., 0.], "lit sec en xi={xi}");
    }

    // détentes : u + 2c = ul + 2cl (resp. u - 2c = ur - 2cr), et xi = u - c
    // (resp. u + c), d'où u = (ul + 2cl + 2xi)/3
    for xi in [ul - cl + 1e-6, 0.5 * (ul - cl + bord_gauche)] {
        let y = bal2prim_sw(riem_sw(wl, wr, xi, &prm), &prm);
        let u = (ul + 2. * cl + 2. * xi) / 3.;
        assert_proche(y[1], u, 1e-12, "vitesse dans la détente gauche");
        assert_proche(y[0], (u - xi) * (u - xi) / G, 1e-12, "hauteur, détente gauche");
        assert_proche(y[2], vl, 1e-12, "v dans la détente gauche");
    }
    for xi in [ur + cr - 1e-6, 0.5 * (ur + cr + bord_droit)] {
        let y = bal2prim_sw(riem_sw(wl, wr, xi, &prm), &prm);
        let u = (ur - 2. * cr + 2. * xi) / 3.;
        assert_proche(y[1], u, 1e-12, "vitesse dans la détente droite");
        assert_proche(y[0], (u - xi) * (u - xi) / G, 1e-12, "hauteur, détente droite");
        assert_proche(y[2], vr, 1e-12, "v dans la détente droite");
    }

    // la hauteur d'eau est continue aux bords du vide
    for xi in [bord_gauche - 1e-9, bord_droit + 1e-9] {
        let w = riem_sw(wl, wr, xi, &prm);
        assert!(w[0].abs() < 1e-12, "h doit tendre vers 0 au bord du vide ({xi})");
    }
    // et elle est positive partout
    for i in 0..=10_000 {
        let xi = -20. + 40. * i as f64 / 10_000.;
        assert!(riem_sw(wl, wr, xi, &prm)[0] >= 0., "h >= 0 en xi={xi}");
    }
}
