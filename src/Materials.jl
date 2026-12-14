"""
    PVDF_TechMan_material_coefficents()

Material coefficients `(C11,e21,K22,rho)` for PVDF in plane-stress configuration.

Values based on:
  (1) - Measurement Specialities Inc. Piezo Film Sensors Technical Manual. Hampton, VA.
  (2) - Kepler RG, Ferroelectric. Pyroelectric, and piezoelectric properties of poly(vinylidene fluoride).
        In: Nalwa HS, editor. Ferroelectric polymers: chemistry, physics and applications. New York: Marcel Dekker; 1995. p. 183–232.
"""
function PVDF_TechMan_material_coefficents()

  #thickness ~ 0.11 mm
  rho = 1780; #kg/m^3) (1)

  d21 = 23e-12;#% C/N (1)
  Ep = 3e+9; # Pa (1)
  nup = 0.392; #% (2)
  epss = 113e-12; # F/m (1)

  # Convert, plane-stress (based on Renzi)
  C11 = Ep/(1-nup^2); # Pa
  e21 = d21*Ep/(1-nup); # C/m^2
  K22 = epss; # F/m

  return (;C11,e21,K22,rho)
end

"""
    PZT5H_material_coefficents(θ)

Material coefficients `(C11,e21,K22,rho)` for PZT5H in plane-stress with poling angle `θ`.

Values based on Yang (2018). An Introduction to the Theory of Piezoelectricity. Doi: 10.1007/978-3-030-03137-4.
"""
function PZT5H_material_coefficents(θ)

  rho = 7500; #(kg/m^3)

  C = [12.6 7.95 8.41 0 0 0
      7.95 12.6 8.41 0 0 0
      8.41 8.41 11.70 0 0 0
      0 0 0 2.30 0 0
      0 0 0 0 2.3 0
      0 0 0 0 0 2.33]*10^10;

  e = [0 0 0 0 17 0
      0 0 0 17 0 0
      -6.5 -6.5 23.3 0 0 0];

  kappa = [1700 0 0
      0 1700 0
      0 0 1470]*8.854*10^-12;

  # Plane-stress formulation
  Sᴱ = inv(C); # Compliance at constant electric field
  d = e*Sᴱ; # Piezoelectric strain coefficients
  Kᵀ = kappa + d*transpose(e); # Permittivity at constant stress

  C11=(8*Sᴱ[2,2])/(Sᴱ[2,2]*Sᴱ[5,5]-sin(θ)^4*(8*Sᴱ[2,3]^2-8*Sᴱ[2,2]*Sᴱ[3,3]+Sᴱ[2,2]*Sᴱ[5,5])+2*cos(θ)^2*sin(θ)^2*(8*Sᴱ[1,3]*Sᴱ[2,2]-8*Sᴱ[1,2]*Sᴱ[2,3]+3*Sᴱ[2,2]*Sᴱ[5,5])-cos(θ)^4*(8*Sᴱ[1,2]^2+Sᴱ[2,2]*(-8*Sᴱ[1,1]+Sᴱ[5,5])))
  e31=(8*(cos(θ)^3*(d[3,2]*Sᴱ[1,2]-d[3,1]*Sᴱ[2,2])+cos(θ)*sin(θ)^2*(d[1,5]*Sᴱ[2,2]-d[3,3]*Sᴱ[2,2]+d[3,2]*Sᴱ[2,3])))/(-Sᴱ[2,2]*Sᴱ[5,5]+sin(θ)^4*(8*Sᴱ[2,3]^2-8*Sᴱ[2,2]*Sᴱ[3,3]+Sᴱ[2,2]*Sᴱ[5,5])-2*cos(θ)^2*sin(θ)^2*(8*Sᴱ[1,3]*Sᴱ[2,2]-8*Sᴱ[1,2]*Sᴱ[2,3]+3*Sᴱ[2,2]*Sᴱ[5,5])+cos(θ)^4*(8*Sᴱ[1,2]^2+Sᴱ[2,2]*(-8*Sᴱ[1,1]+Sᴱ[5,5])))
  kappa33=1/Sᴱ[2,2]*(-cos(θ)^2*d[3,2]^2+cos(θ)^2*Kᵀ[3,3]*Sᴱ[2,2]+Kᵀ[1,1]*sin(θ)^2*Sᴱ[2,2]+(8*(cos(θ)^3*(d[3,2]*Sᴱ[1,2]-d[3,1]*Sᴱ[2,2])+cos(θ)*sin(θ)^2*(d[1,5]*Sᴱ[2,2]-d[3,3]*Sᴱ[2,2]+d[3,2]*Sᴱ[2,3]))^2)/(-Sᴱ[2,2]*Sᴱ[5,5]+sin(θ)^4*(8*Sᴱ[2,3]^2-8*Sᴱ[2,2]*Sᴱ[3,3]+Sᴱ[2,2]*Sᴱ[5,5])-2*cos(θ)^2*sin(θ)^2*(8*Sᴱ[1,3]*Sᴱ[2,2]-8*Sᴱ[1,2]*Sᴱ[2,3]+3*Sᴱ[2,2]*Sᴱ[5,5])+cos(θ)^4*(8*Sᴱ[1,2]^2+Sᴱ[2,2]*(-8*Sᴱ[1,1]+Sᴱ[5,5]))))

  return (;C11,e31,kappa33,rho)
end

PZT5H_material_coefficents() = PZT5H_material_coefficents(0.0)

"""
    isotropic_elastic_coefficents(E,ν)

Generate 3d isotropic elastic coefficients for a material with Young's modulus `E` and Poisson's ratio `ν` in Voigt notation.
"""
function isotropic_elastic_coefficents(E,ν)
  Ex = E; vxy = ν; Gxy = Ex/(2*(1 + vxy))
  λ = Ex*vxy/((1 + vxy)*(1 - 2*vxy))
  C = [
      λ + 2*Gxy λ λ  0 0 0
      λ λ + 2*Gxy λ 0 0 0
      λ λ λ + 2*Gxy 0 0 0
      0 0 0 Gxy 0 0
      0 0 0 0 Gxy 0
      0 0 0 0 0 Gxy
  ]
  return C
end

"""
    plane_stress_elastic_coefficents(E,ν)

Generate 2d plane-stress elastic coefficients for a material with Young's modulus `E` and Poisson's ratio `ν` in Voigt notation.
"""
function plane_stress_elastic_coefficents(E,ν)
  C = isotropic_elastic_coefficents(E,ν)
  S = inv(C)
  # xx, yy, xy components -- σ_zx, σ_zy, σ_zz = 0
  S_planestress = S[[1,2,6],[1,2,6]]
  C_planestress = inv(S_planestress)
  return C_planestress
end

function PZT5H_material_coefficents_3d()
  ρ = 7500; #(kg/m^3)
  C = [12.6 7.95 8.41 0 0 0
      7.95 12.6 8.41 0 0 0
      8.41 8.41 11.70 0 0 0
      0 0 0 2.30 0 0
      0 0 0 0 2.3 0
      0 0 0 0 0 2.33]*10^10;
  e = [0 0 0 0 17 0
      0 0 0 17 0 0
      -6.5 -6.5 23.3 0 0 0];
  K = [1700 0 0
      0 1700 0
      0 0 1470]*8.854*10^-12;
  return C,e,K,ρ
end

"""
    PZT5H_plane_stress_coefficents()

Material coefficients `(C,e,K,ρ)` for PZT5H in plane-stress configuration.

Values based on Yang (2018). An Introduction to the Theory of Piezoelectricity. Doi: 10.1007/978-3-030-03137-4.

Note: this recovers PZT5H_material_coefficents(0) under plane-strain assumptions.
"""
function PZT5H_plane_stress_coefficents()
  C,e,K,ρ = PZT5H_material_coefficents_3d()
  C_ps,e_ps,K_ps = compute_plane_stress_coefficients(C,e,K)
  return C_ps,e_ps,K_ps,ρ
end

function PVDF_material_coefficents()
  ρ = 1780; #(kg/m^3)

  Cd = [
      3.61 1.61 1.42 0.00 0.00 0.00
      1.61 3.13 1.31 0.00 0.00 0.00
      1.42 1.31 1.63 0.00 0.00 0.00
      0.00 0.00 0.00 0.55 0.00 0.00
      0.00 0.00 0.00 0.00 0.59 0.00
      0.00 0.00 0.00 0.00 0.00 0.69
  ]*10^9; # N/m^2
  e0 = 8.854*10^-12; # F/m
  eT = [
      7.35 0.00 0.00
      0.00 9.27 0.00
      0.00 0.00 7.75
  ]*e0;
  g = [
      0.00 0.00  0.00  0.00 -0.33 0.00
      0.00 0.00  0.00 -0.27  0.00 0.00
      0.21 0.03 -0.46  0.00  0.00 0.00
  ]; # Vm/N;
  h = g*Cd;
  d = eT*g;
  BT = inv(eT);
  BS = BT + g*h';
  kappa = inv(BS);
  Sd = inv(Cd);
  Se = Sd + d'*g;
  C = inv(Se);
  e = d*C;
  return C,e,kappa,ρ
end

"""
    PVDF_plane_stress_coefficents()

Material coefficients `(C,e,K,ρ)` for PVDF in plane-stress configuration.

Based on Roh et al.: Characterization of All the Elastic, Dielectric, and Piezoelectric Constants of Uniaxially Oriented Poled PVDF Films
http://ieeexplore.ieee.org/document/1009344/
"""
function PVDF_plane_stress_coefficents()
  C,e,K,ρ = PVDF_material_coefficents()
  C_ps,e_ps,K_ps = compute_plane_stress_coefficients(C,e,K)
  return C_ps,e_ps,K_ps,ρ
end

# plane stress
function compute_plane_stress_coefficients(C::AbstractMatrix, e::AbstractMatrix, K::AbstractMatrix)
  CAA = C[[1,2,6],[1,2,6]]
  CBB = C[[3,4,5],[3,4,5]]
  CAB = C[[1,2,6],[3,4,5]]
  CBA = C[[3,4,5],[1,2,6]]
  e3A = e[[3],[1,2,6]]
  e3B = e[[3],[3,4,5]]

  C2d = CAA - CAB * inv(CBB) * CBA
  e2d = e3A' - CAB * inv(CBB) * e3B'
  K2d = K[[3],[3]] + e3B * inv(CBB) * e3B'
  return C2d,e2d,K2d
end