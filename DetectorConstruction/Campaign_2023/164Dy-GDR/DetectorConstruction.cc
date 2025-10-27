/*
utr - Geant4 simulation of the UTR at HIGS
Copyright (C) 2017 the developing team (see README.md)

This file is part of utr.

utr is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

utr is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with utr.  If not, see <http://www.gnu.org/licenses/>.
*/

#include "DetectorConstruction.hh"
#include "DetectorConstructionConfig.hh"
#include "utrConfig.h"

#include "G4PhysicalConstants.hh"
#include "G4SystemOfUnits.hh"
#include "G4ios.hh"

// Materials
#include "G4NistManager.hh"
#include "Materials.hh"
#include "Units.hh"

// Geometry
#include "G4Box.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4SubtractionSolid.hh"
#include "G4Tubs.hh"
#include "G4UnionSolid.hh"
#include "G4VisAttributes.hh"
#include "Wheel.hh"
#include "globals.hh"

// Detectors
#include "CeBr3_2x2.hh"
#include "HPGe_Clover.hh"
#include "HPGe_Coaxial.hh"
#include "HPGe_Collection.hh"
#include "LaBr_3x3.hh"

// Sensitive Detectors
#include "EnergyDepositionSD.hh"
#include "G4SDManager.hh"
#include "ParticleSD.hh"
#include "SecondarySD.hh"

#include <string>
using std::string;

#include <vector>
using std::vector;

#include <array>
using std::array;

#include <algorithm>

HPGe_Collection hpge_Collection;

struct DetectorPosition {
  const string id;
  const double theta;
  const double phi;
  const double distance;
  const double intrinsicRotationAngle;
  const double filterThicknessCu;
  const double filterThicknessPb;
  const G4ThreeVector targetPosOffset;
  const void *detectorType = nullptr; // Pointer to the detector type, e.g., HPGe_Coaxial, LaBr_3x3, etc. This can be used to store additional properties or methods related to the detector.
};

// The setup ELOG entry https://elog.ikp.physik.tu-darmstadt.de/cloverdrasi_2023/42 only lists quickly measured, approximate filter thicknesses of 1mm or 2mm for Cu and 1mm or 2.5mm for Pb filters.
const auto filterCuThickness = 2.0 * mm; // Aka 2mm Cu filter
const auto filterPbThickness10 = 1.0 * mm; // Aka 1mm Pb filter
const auto filterPbThickness15 = 1.5875 * mm; // Aka 1.58mm Pb filter
const auto filterPbThickness17 = 1.7 * mm; // Aka 1.7mm Pb filter
const auto filterPbThickness25 = 2.5 * mm; // Aka 2.5mm Pb filter
const auto filterPbThickness31 = 3.175 * mm; // Aka 3.17mm Pb filter
const auto filterPbThickness63 = 6.35 * mm; // Aka 6.35mm Pb filter

// Detector positions from photogrammetry
array<DetectorPosition, 4> labr_positions{
    DetectorPosition{"LaBr_5", 88.05 * degree, 180.86 * degree, 83.961 * mm, 0, filterCuThickness, 2 * filterPbThickness25 + filterPbThickness10, G4ThreeVector(0, 0.77 * mm, -4.17 * mm)},
    DetectorPosition{"LaBr_7", 88.85 * degree, 268.29 * degree, 84.981 * mm, 0, filterCuThickness, 2 * filterPbThickness25 + filterPbThickness10, G4ThreeVector(-8.14 * mm, 0, -3.68 * mm)},
    DetectorPosition{"LaBr_B6", 135.49 * degree, 228.31 * degree, 130.228 * mm, 0, filterCuThickness, filterPbThickness25, G4ThreeVector(0, 0, 0)},
    DetectorPosition{"LaBr_B8", 134.39 * degree, 314.99 * degree, 121.236 * mm, 0, filterCuThickness, filterPbThickness25, G4ThreeVector(0, 0, 0)},
};

array<DetectorPosition, 4> hpge_positions{
    DetectorPosition{"HPGe_1", 90.00 * degree, 0.00 * degree, 91.500 * mm, 0, filterCuThickness, filterPbThickness15 + filterPbThickness17 + filterPbThickness63, G4ThreeVector(0, 0.33 * mm, -0.07 * mm), &hpge_Collection.HPGe_60_TUNL_40663},
    DetectorPosition{"HPGe_3", 91.48 * degree, 89.53 * degree, 94.661 * mm, 0, filterCuThickness, filterPbThickness15 + filterPbThickness17 + filterPbThickness63, G4ThreeVector(-15.42 * mm, 0, -6.10 * mm), &hpge_Collection.HPGe_60_TUNL_21033},
    DetectorPosition{"HPGe_B2", 120.62 * degree, 53.38 * degree, 95.173 * mm, 0, filterCuThickness, 2 * filterPbThickness31, G4ThreeVector(0, 0, 0), &hpge_Collection.HPGe_60_TUNL_31061},
    DetectorPosition{"HPGe_B4", 132.49 * degree, 134.91 * degree, 102.821 * mm, 0, filterCuThickness, 2 * filterPbThickness31, G4ThreeVector(0, 0, 0), &hpge_Collection.HPGe_60_TUNL_30986},
};

array<DetectorPosition, 3> cebr_positions{
    DetectorPosition{"CeBr_2", 90.95 * degree, 44.25 * degree, 103.083 * mm, 0, filterCuThickness, filterPbThickness25, G4ThreeVector(0, 0, 0)},
    DetectorPosition{"CeBr_4", 87.05 * degree, 135.00 * degree, 127.742 * mm, 0, filterCuThickness, filterPbThickness25, G4ThreeVector(0, 0, 0)},
    DetectorPosition{"CeBr_8", 90.71 * degree, 311.42 * degree, 90.985 * mm, 0, filterCuThickness, filterPbThickness25, G4ThreeVector(0, 0, 0)},
};

DetectorConstruction::DetectorConstruction() {}

DetectorConstruction::~DetectorConstruction() {}

G4VPhysicalVolume *DetectorConstruction::Construct() {

  const G4Colour invisible(1.0, 1.0, 1.0, 0.);
  const G4Colour white(1.0, 1.0, 1.0);
  const G4Colour lightGrey(0.75, 0.75, 0.75);
  const G4Colour grey(0.5, 0.5, 0.5);
  const G4Colour transparentGrey(0.5, 0.5, 0.5, 0.5);
  const G4Colour darkGrey(0.25, 0.25, 0.25);
  const G4Colour black(0.0, 0.0, 0.0);
  const G4Colour red(1.0, 0.0, 0.0);
  const G4Colour green(0.0, 1.0, 0.0);
  const G4Colour blue(0.0, 0.0, 1.0);
  const G4Colour cyan(0.0, 1.0, 1.0);
  const G4Colour magenta(1.0, 0.0, 1.0);
  const G4Colour yellow(1.0, 1.0, 0.0);
  const G4Colour orange(1.0, 0.5, 0.0);

  G4NistManager *nist = G4NistManager::Instance();

  // =============== Measurements ===============

  const auto feet = 12 * inch;

  // --------------- Room ---------------

  // from nutr
  const auto gvWallThickness = 600. * mm; // Thickness of the permanent wall.
  const auto gvWallWidth = 2000. * mm; // Estimated, width and height should be large enough to take into account the effect of the wall on the HIγS beam.
  const auto gvWallHeight = 2000. * mm; // Estimated
  const auto gvWallHoleRadius = 2. * inch; // Estimated
  const auto gvUpstreamWallToTargetPos = 2466. * mm; // From ELOG https://elog.ikp.physik.tu-darmstadt.de/cloverdrasi_2023/42
  const auto gvRoomLength = 8884. * mm; // Measured off utr drawings
  const auto gvDownstreamWallToTargetPos = gvRoomLength - gvUpstreamWallToTargetPos;
  const auto gvRoomHeight = 5512. * mm; // Distance floor to top-end of metal bars (?). Does the utr even have a proper concrete ceiling? Measured off utr drawings
  const auto gvBeamLineToSideWall = 5004. * mm; // Measured off utr drawings
  const auto gvBeamLineHeight = 1880. * mm; // Distance beam line to floor. Read off utr drawings
  const auto gvFloorThickness = 203. * mm; // Measured off utr drawings
  const auto gvSideWallThickness = 162. * mm; // Measured off utr drawings
  const auto gvUpstreamWallHoleAperture = 4. * inch; // nutr
  // --------------- General ---------------

  const auto subtractionSolidBuffer = 10. * mm; // G4SubtractionSolid doesn't always fully cut solids when the cutting solid is equal in dimension to the to be cut solid, hence, add some buffer

  // ------------- GV Pb Walls --------------
  // All Pb wall measures are estimated from pictures, but they anyways should not contribute much to the simulation
  const auto gvFirstLeadWallToTargetPos = -800. * mm;
  const auto gvFirstLeadWallLength = 100. * mm;
  const auto gvFirstLeadWallHeight = 800. * mm;
  const auto gvFirstLeadWallWidth = 800. * mm;
  const auto gvFirstLeadWallHoleSize = 140. * mm; // Cylinder hole

  const auto gvSecondLeadWallToTargetPos = -250. * mm;
  const auto gvSecondLeadWallLength = 80. * mm;
  const auto gvSecondLeadWallHeight = 140. * mm;
  const auto gvSecondLeadWallWidth = gvSecondLeadWallHeight; // Square wall
  const auto gvSecondLeadWallHoleSize = 52. * mm; // Cylinder hole

  // ----------------- Wheel ---------------
  const auto WheelToTarget = 100. * mm; // Distance from the wheel to the target position

  // --------------- Beam Pipe ---------------
  const auto beamPipeOuterDiameter = 51. * mm; // From ELOG https://elog.ikp.physik.tu-darmstadt.de/cloverdrasi_2023/42
  const auto beamPipeInnerDiameter = 44.2 * mm; // From ELOG https://elog.ikp.physik.tu-darmstadt.de/cloverdrasi_2023/42
  const auto beamPipeRelativeAirDensity = (1013.25 - 0.021) / 1013.25; // From ELOG https://elog.ikp.physik.tu-darmstadt.de/cloverdrasi_2023/42: A vacuum pump can be attached to the beam pipe to evacuate the beam line. If the pump is running at maximum power, a value of 0.021 mBar was read off on the vacuum gauge.

  const double beamPipeDownstreamLidToTargetPosition = 927. * mm; // From ELOG https://elog.ikp.physik.tu-darmstadt.de/cloverdrasi_2023/42
  const double beamPipeUpstreamLidToTargetPosition = 2233. * mm; // From ELOG https://elog.ikp.physik.tu-darmstadt.de/cloverdrasi_2023/42

  const double beamPipeInsertPipeLidThickness = 2. * mm; // From nutr: Estimated
  const double beamPipeInsertPipeLidOuterDiameter = 2.16 * inch; // From nutr: Estimated
  const double beamPipeInsertPipeFrontLength = 80. * mm; // From pictures: Estimated
  const double beamPipeInsertPipeFrontHoleWidth = 3.01 * mm; // From ELOG https://elog.ikp.physik.tu-darmstadt.de/cloverdrasi_2023/17
  const double beamPipeInsertPipeMainLength = beamPipeDownstreamLidToTargetPosition - beamPipeInsertPipeLidThickness - beamPipeInsertPipeFrontLength / 2.; // From nutr
  const double beamPipeInsertPipeInnerDiameter = 38.5 * mm; // From nutr
  const double beamPipeInsertPipeFrontInnerDiameter = beamPipeInsertPipeInnerDiameter; // From nutr: Estimated

  const double beamPipeLength = beamPipeDownstreamLidToTargetPosition + beamPipeUpstreamLidToTargetPosition;

  const double beamPipeUpstreamCapLidThickness = 2. * mm; // From nutr
  const double beamPipeUpstreamCapOuterDiameter = 2.3 * inch; // From nutr
  const double beamPipeUpstreamCapLength = 1. * inch; // From nutr

  const auto beamPipeZ = -beamPipeLength / 2. + (beamPipeDownstreamLidToTargetPosition - beamPipeInsertPipeLidThickness);

  //  =============== Construction ===============
  //  --------------- World ---------------

  const auto worldX = (gvBeamLineToSideWall + gvSideWallThickness) * 2;
  const auto worldY = std::max(gvBeamLineHeight + gvFloorThickness, gvRoomHeight - gvBeamLineHeight) * 2;
  const auto worldZ = (std::max(gvUpstreamWallToTargetPos, gvDownstreamWallToTargetPos) + gvWallThickness) * 2;

  auto *worldSolid = new G4Box("worldSolid", worldX / 2., worldY / 2., worldZ / 2.);
  auto *worldLogical = new G4LogicalVolume(worldSolid, nist->FindOrBuildMaterial("G4_AIR"), "worldLogical");
  G4VPhysicalVolume *worldPhysical = new G4PVPlacement(nullptr, G4ThreeVector(), worldLogical, "world", nullptr, false, 0);
  auto worldVis = G4VisAttributes(red);
  worldVis.SetForceWireframe(true);
  worldLogical->SetVisAttributes(worldVis);

  // --------------- Floor and Walls ---------------

  auto *gvFloorSolid = new G4Box("gvFloorSolid", worldX / 2., gvFloorThickness / 2., worldZ / 2.);
  auto *gvFloorLogical = new G4LogicalVolume(gvFloorSolid, nist->FindOrBuildMaterial("G4_CONCRETE"), "gvFloorLogical");
  new G4PVPlacement(nullptr, G4ThreeVector(0, -(gvBeamLineHeight + gvFloorThickness / 2.), 0), gvFloorLogical, "gvFloor", worldLogical, false, 0);
  gvFloorLogical->SetVisAttributes(grey);

  auto *gvSideWallSolid = new G4Box("gvSideWallSolid", gvSideWallThickness / 2., gvRoomHeight / 2., gvRoomLength / 2.);
  auto *gvSideWallLogical = new G4LogicalVolume(gvSideWallSolid, nist->FindOrBuildMaterial("G4_CONCRETE"), "gvSideWallLogical");
  new G4PVPlacement(nullptr, G4ThreeVector(-(gvBeamLineToSideWall + gvSideWallThickness / 2.), gvRoomHeight / 2. - gvBeamLineHeight, gvRoomLength / 2. - gvUpstreamWallToTargetPos), gvSideWallLogical, "gvSideWall", worldLogical, false, 0);
  auto gvSideWallVis = G4VisAttributes(grey);
  gvSideWallVis.SetForceWireframe(true);
  gvSideWallLogical->SetVisAttributes(gvSideWallVis);

  auto *gvUpstreamWallSolidBox = new G4Box("gvUpstreamWallSolidBox", worldX / 2., gvRoomHeight / 2., gvWallThickness / 2.);
  auto *gvUpstreamWallSolidHole = new G4Tubs("gvUpstreamWallSolidHole", 0., gvUpstreamWallHoleAperture / 2., gvWallThickness / 2. + subtractionSolidBuffer, 0., twopi);
  auto *gvUpstreamWallSolid = new G4SubtractionSolid("gvUpstreamWallSolid", gvUpstreamWallSolidBox, gvUpstreamWallSolidHole, nullptr, G4ThreeVector(0, -(gvRoomHeight / 2. - gvBeamLineHeight), 0));
  auto *gvUpstreamWallLogical = new G4LogicalVolume(gvUpstreamWallSolid, nist->FindOrBuildMaterial("G4_CONCRETE"), "gvUpstreamWallLogical");
  new G4PVPlacement(nullptr, G4ThreeVector(0, gvRoomHeight / 2. - gvBeamLineHeight, -(gvUpstreamWallToTargetPos + gvWallThickness / 2.)), gvUpstreamWallLogical, "gvUpstreamWall", worldLogical, false, 0);
  gvUpstreamWallLogical->SetVisAttributes(transparentGrey);

  auto *gvDownstreamWallSolid = new G4Box("gvDownstreamWallSolid", worldX / 2., gvRoomHeight / 2., gvWallThickness / 2.);
  auto *gvDownstreamWallLogical = new G4LogicalVolume(gvDownstreamWallSolid, nist->FindOrBuildMaterial("G4_CONCRETE"), "gvDownstreamWallLogical");
  new G4PVPlacement(nullptr, G4ThreeVector(0, gvRoomHeight / 2. - gvBeamLineHeight, gvDownstreamWallToTargetPos + gvWallThickness / 2.), gvDownstreamWallLogical, "gvDownstreamWall", worldLogical, false, 0);
  gvDownstreamWallLogical->SetVisAttributes(transparentGrey);

  // --------------- UTR Pb Walls ---------------

  auto *gvFirstLeadWallSolidBox = new G4Box("gvFirstLeadWallSolidBox", gvFirstLeadWallWidth / 2., gvFirstLeadWallHeight / 2., gvFirstLeadWallLength / 2.);
  auto *gvFirstLeadWallSolidHole = new G4Tubs("gvFirstLeadWallSolidHole", 0., gvFirstLeadWallHoleSize / 2., gvFirstLeadWallLength / 2. + subtractionSolidBuffer, 0., twopi);
  auto *gvFirstLeadWallSolid = new G4SubtractionSolid("gvFirstLeadWallSolid", gvFirstLeadWallSolidBox, gvFirstLeadWallSolidHole);
  auto *gvFirstLeadWallLogical = new G4LogicalVolume(gvFirstLeadWallSolid, nist->FindOrBuildMaterial("G4_Pb"), "gvFirstLeadWallLogical");
  new G4PVPlacement(nullptr, G4ThreeVector(0, 0, gvFirstLeadWallToTargetPos), gvFirstLeadWallLogical, "gvFirstLeadWall", worldLogical, false, 0);
  gvFirstLeadWallLogical->SetVisAttributes(green);

  auto *gvSecondLeadWallSolidBox = new G4Box("gvSecondLeadWallSolidBox", gvSecondLeadWallWidth / 2., gvSecondLeadWallHeight / 2., gvSecondLeadWallLength / 2.);
  auto *gvSecondLeadWallSolidHole = new G4Tubs("gvSecondLeadWallSolidHole", 0., gvSecondLeadWallHoleSize / 2., gvSecondLeadWallLength / 2. + subtractionSolidBuffer, 0., twopi);
  auto *gvSecondLeadWallSolid = new G4SubtractionSolid("gvSecondLeadWallSolid", gvSecondLeadWallSolidBox, gvSecondLeadWallSolidHole);
  auto *gvSecondLeadWallLogical = new G4LogicalVolume(gvSecondLeadWallSolid, nist->FindOrBuildMaterial("G4_Pb"), "gvSecondLeadWallLogical");
  new G4PVPlacement(nullptr, G4ThreeVector(0, 0, gvSecondLeadWallToTargetPos), gvSecondLeadWallLogical, "gvSecondLeadWall", worldLogical, false, 0);
  gvSecondLeadWallLogical->SetVisAttributes(green);

  // --------------- Wheel ----------------
  // Wheel is already constructed in Wheel.cc, so no need to construct it here again.
  Wheel wheel(worldLogical);
  wheel.Construct(G4ThreeVector(0., 0., WheelToTarget + wheel.Get_Length() * 0.5));

  // --------------- Beam Pipe ---------------
  // Main pipe

  auto *beamPipeVacuumMaterial = nist->ConstructNewGasMaterial("beamPipeVacuum", "G4_AIR", 293. * kelvin, beamPipeRelativeAirDensity * atmosphere);

  auto *beamPipeSolid = new G4Tubs("beamPipeSolid", 0., beamPipeOuterDiameter / 2., beamPipeLength / 2., 0., twopi);
  auto *beamPipeLogical = new G4LogicalVolume(beamPipeSolid, nist->FindOrBuildMaterial("G4_Al"), "beamPipeLogical");
  new G4PVPlacement(nullptr, G4ThreeVector(0, 0, beamPipeZ), beamPipeLogical, "beamPipe", worldLogical, false, 0);

  auto *beamPipeVacuumSolid = new G4Tubs("beamPipeVacuumSolid", 0., beamPipeInnerDiameter / 2., beamPipeLength / 2., 0., twopi);
  auto *beamPipeVacuumLogical = new G4LogicalVolume(beamPipeVacuumSolid, beamPipeVacuumMaterial, "beamPipeVacuumLogical");
  new G4PVPlacement(nullptr, G4ThreeVector(0, 0, 0), beamPipeVacuumLogical, "beamPipeVacuum", beamPipeLogical, false, 0);
  beamPipeVacuumLogical->SetVisAttributes(cyan);

  // Upstream cap

  auto *beamPipeUpstreamCapSolid = new G4Tubs("beamPipeUpstreamCapSolid", beamPipeOuterDiameter / 2., beamPipeUpstreamCapOuterDiameter / 2., beamPipeUpstreamCapLength / 2., 0., twopi);
  auto *beamPipeUpstreamCapLogical = new G4LogicalVolume(beamPipeUpstreamCapSolid, nist->FindOrBuildMaterial("G4_Al"), "beamPipeUpstreamCapLogical");
  new G4PVPlacement(nullptr, G4ThreeVector(0, 0, beamPipeZ - (beamPipeLength / 2. - beamPipeUpstreamCapLength / 2.)), beamPipeUpstreamCapLogical, "beamPipeUpstreamCap", worldLogical, false, 0);

  auto *beamPipeUpstreamCapLidSolid = new G4Tubs("beamPipeUpstreamCapLidSolid", 0., beamPipeUpstreamCapOuterDiameter / 2., beamPipeUpstreamCapLidThickness / 2., 0., twopi);
  auto *beamPipeUpstreamCapLidLogical = new G4LogicalVolume(beamPipeUpstreamCapLidSolid, nist->FindOrBuildMaterial("G4_Al"), "beamPipeUpstreamCapLidLogical");
  new G4PVPlacement(nullptr, G4ThreeVector(0, 0, beamPipeZ - (beamPipeLength / 2. + beamPipeUpstreamCapLidThickness / 2.)), beamPipeUpstreamCapLidLogical, "beamPipeUpstreamCapLid", worldLogical, false, 0);

  // Insert pipe

  auto *beamPipeInsertPipeLidSolid = new G4Tubs("beamPipeInsertPipeLidSolid", 0., beamPipeInsertPipeLidOuterDiameter / 2., beamPipeInsertPipeLidThickness / 2., 0., twopi);
  auto *beamPipeInsertPipeLidLogical = new G4LogicalVolume(beamPipeInsertPipeLidSolid, nist->FindOrBuildMaterial("G4_Al"), "beamPipeInsertPipeLidLogical");
  new G4PVPlacement(nullptr, G4ThreeVector(0, 0, beamPipeZ + (beamPipeLength + beamPipeInsertPipeLidThickness) / 2.), beamPipeInsertPipeLidLogical, "beamPipeInsertPipeLid", worldLogical, false, 0);

  auto *beamPipeInsertPipeSolid = new G4Tubs("beamPipeInsertPipeSolid", beamPipeInsertPipeInnerDiameter / 2., beamPipeInnerDiameter / 2., beamPipeInsertPipeMainLength / 2., 0., twopi);
  auto *beamPipeInsertPipeLogical = new G4LogicalVolume(beamPipeInsertPipeSolid, nist->FindOrBuildMaterial("G4_Al"), "beamPipeInsertPipeLogical");
  new G4PVPlacement(nullptr, G4ThreeVector(0, 0, beamPipeLength / 2. - beamPipeInsertPipeMainLength / 2.), beamPipeInsertPipeLogical, "beamPipeInsertPipe", beamPipeVacuumLogical, false, 0);

  auto *beamPipeInsertPipeFrontSolid = new G4Tubs("beamPipeInsertPipeFrontSolid", beamPipeInsertPipeFrontInnerDiameter / 2., beamPipeInnerDiameter / 2., beamPipeInsertPipeFrontLength / 2., 0., twopi);
  auto *beamPipeInsertPipeFrontHoleSolid = new G4Box("beamPipeInsertPipeFrontHoleSolid", beamPipeOuterDiameter / 2., beamPipeInsertPipeFrontHoleWidth / 2., beamPipeInsertPipeFrontLength / 2. + subtractionSolidBuffer);
  auto *beamPipeInsertPipeFrontSolidCut = new G4SubtractionSolid("beamPipeInsertPipeFrontSolidCut", beamPipeInsertPipeFrontSolid, beamPipeInsertPipeFrontHoleSolid);
  auto *beamPipeInsertPipeFrontLogical = new G4LogicalVolume(beamPipeInsertPipeFrontSolidCut, nist->FindOrBuildMaterial("G4_Al"), "beamPipeInsertPipeFrontLogical");
  new G4PVPlacement(nullptr, G4ThreeVector(0, 0, -beamPipeZ), beamPipeInsertPipeFrontLogical, "beamPipeInsertPipeFront", beamPipeVacuumLogical, false, 0);

  // --------------- Detectors ---------------

  HPGe_Collection hpge_Collection;

  vector<HPGe_Coaxial> hpges;
  for (auto det_pos : hpge_positions) {
    hpges.push_back(HPGe_Coaxial(worldLogical, det_pos.id));
    hpges[hpges.size() - 1].setProperties(*const_cast<HPGe_Coaxial_Properties *>(static_cast<const HPGe_Coaxial_Properties *>(det_pos.detectorType)));
    hpges[hpges.size() - 1].useDewar();
    hpges[hpges.size() - 1].Add_Filter("G4_Cu", det_pos.filterThicknessCu, -1.);
    hpges[hpges.size() - 1].Add_Filter("G4_Pb", det_pos.filterThicknessPb, -1.);
    hpges[hpges.size() - 1].Construct(det_pos.targetPosOffset, det_pos.theta, det_pos.phi, det_pos.distance, det_pos.intrinsicRotationAngle);
  }

  vector<LaBr_3x3> labrs;
  for (auto det_pos : labr_positions) {
    labrs.push_back(LaBr_3x3(worldLogical, det_pos.id));
    labrs[labrs.size() - 1].useHousing();
    labrs[labrs.size() - 1].Add_Filter("G4_Cu", det_pos.filterThicknessCu, -1.);
    labrs[labrs.size() - 1].Add_Filter("G4_Pb", det_pos.filterThicknessPb, -1.);
    labrs[labrs.size() - 1].Construct(det_pos.targetPosOffset, det_pos.theta, det_pos.phi, det_pos.distance);
  }

  vector<CeBr3_2x2> cebrs;
  for (auto det_pos : cebr_positions) {
    cebrs.push_back(CeBr3_2x2(worldLogical, det_pos.id));
    cebrs[cebrs.size() - 1].Add_Filter("G4_Cu", det_pos.filterThicknessCu, -1.);
    cebrs[cebrs.size() - 1].Add_Filter("G4_Pb", det_pos.filterThicknessPb, -1.);
    cebrs[cebrs.size() - 1].Construct(det_pos.targetPosOffset, det_pos.theta, det_pos.phi, det_pos.distance);
  }

  // --------------- Targets ---------------
  // TARGET variable content is supplied by the cmake variable TARGET supplied via the -DTARGET=VALUE argument to cmake
  // Geometric beam widening from 9mm collimator to target position:
  // From H.R. Weller et al. Prog. Part. Nucl. Phys. 62, 257 (2009): "collimator is located about 60 m away from the collision point."
  // From U. Friman-Gayer and S. Finch private communication: "It is 53 m from the beam collision point to collimator"
  const auto collimatorRoomCollimatorToTargetPos = 10858 * mm; // From ELOG https://elog.ikp.physik.tu-darmstadt.de/cloverdrasi_2023/42
  const auto collimatorRoomCollimatorAperture = 9. * mm;
  const auto collisionPointToCollimator = 53. * m;
  const auto collisionPointToTargetPos = collisionPointToCollimator + collimatorRoomCollimatorToTargetPos;
  const auto beamDiameterAtTargetPos = collimatorRoomCollimatorAperture * collisionPointToTargetPos / collisionPointToCollimator;
  // const auto beamDiameterAtTargetPos = std::floor(beamDiameterAtTargetPosExact /(0.1*mm)) * (0.1*mm);

  std::cout << "DetectorConstruction: Requested TARGET is '" << TARGET << "'\n";
  if (TARGET == "164Dy") {

    // -------------- Target container holder -----------------
    // Information from ELOG https://elog.ikp.physik.tu-darmstadt.de/cloverdrasi_2023/17

    const auto target164DyContainerHolderBigRingOuterDiameter = 38.3 * mm;
    const auto target164DyContainerHolderBigRingInnerDiameter = 34.3 * mm;
    const auto target164DyContainerHolderBigRingLength = 12. * mm;

    const auto target164DyContainerHolderSmallRingOuterDiameter = 20. * mm;
    const auto target164DyContainerHolderSmallRingInnerDiameter = 16.16 * mm;
    const auto target164DyContainerHolderSmallRingLength = 6.5 * mm;

    const auto target164DyContainerHolderCrossWidth = 42. * mm;
    const auto target164DyContainerHolderCrossHeight = 38. * mm;
    const auto target164DyContainerHolderCrossThickness = 3. * mm;
    const auto target164DyContainerHolderCrossLength = target164DyContainerHolderSmallRingLength;

    auto *target164DyContainerHolderBigRingSolid = new G4Tubs("target164DyContainerHolderBigRingSolid", target164DyContainerHolderBigRingInnerDiameter / 2., target164DyContainerHolderBigRingOuterDiameter / 2., target164DyContainerHolderBigRingLength / 2., 0., twopi);
    auto *target164DyContainerHolderSmallRingSolid = new G4Tubs("target164DyContainerHolderSmallRingSolid", target164DyContainerHolderSmallRingInnerDiameter / 2., target164DyContainerHolderSmallRingOuterDiameter / 2., target164DyContainerHolderSmallRingLength / 2., 0., twopi);
    auto *target164DyContainerHolderBothRingsSolid = new G4UnionSolid("target164DyContainerHolderBothRingsSolid", target164DyContainerHolderBigRingSolid, target164DyContainerHolderSmallRingSolid, nullptr, G4ThreeVector(0, 0, target164DyContainerHolderBigRingLength / 2. - target164DyContainerHolderSmallRingLength / 2.));

    auto *target164DyContainerHolderCrossVertSolid = new G4Box("target164DyContainerHolderCrossSolid", target164DyContainerHolderCrossThickness / 2., target164DyContainerHolderCrossHeight / 2., target164DyContainerHolderCrossLength / 2.);
    auto *target164DyContainerHolderCrossHoriSolid = new G4Box("target164DyContainerHolderCrossSolid", target164DyContainerHolderCrossWidth / 2., target164DyContainerHolderCrossThickness / 2., target164DyContainerHolderCrossLength / 2.);
    auto *target164DyContainerHolderCrossJoinedSolid = new G4UnionSolid("target164DyContainerHolderCrossJoinedSolid", target164DyContainerHolderCrossVertSolid, target164DyContainerHolderCrossHoriSolid);
    auto *target164DyContainerHolderCrossCut = new G4Tubs("target164DyContainerHolderCrossCut", 0, target164DyContainerHolderSmallRingInnerDiameter / 2., target164DyContainerHolderCrossLength / 2. + subtractionSolidBuffer, 0, twopi);
    auto *target164DyContainerHolderCrossSolid = new G4SubtractionSolid("target164DyContainerHolderCrossSolid", target164DyContainerHolderCrossJoinedSolid, target164DyContainerHolderCrossCut);

    auto *target164DyContainerHolderSolid = new G4UnionSolid("target164DyContainerHolderSolid", target164DyContainerHolderBothRingsSolid, target164DyContainerHolderCrossSolid, nullptr, G4ThreeVector(0, 0, target164DyContainerHolderBigRingLength / 2. - target164DyContainerHolderCrossLength / 2.));

    auto *target164DyContainerHolderLogical = new G4LogicalVolume(target164DyContainerHolderSolid, nist->FindOrBuildMaterial("G4_POLYETHYLENE"), "target164DyContainerHolderLogical");
    new G4PVPlacement(nullptr, G4ThreeVector(0, 0, -beamPipeZ), target164DyContainerHolderLogical, "target164DyContainerHolder", beamPipeVacuumLogical, false, 0);
    target164DyContainerHolderLogical->SetVisAttributes(transparentGrey);

    // ---------------- Target container ----------------------
    // Information from ELOG https://elog.ikp.physik.tu-darmstadt.de/cloverdrasi_2023/10

    const auto target164DyContainerOuterDiameter = 16. * mm;
    const auto target164DyContainerInnerDiameter = 13. * mm;
    const auto target164DyContainerOuterLength = 26. * mm;
    const auto target164DyContainerLidLength = 1.5 * mm;
    const auto target164DyContainerBottomLength = 1 * mm;
    const auto target164DyContainerInnerLength = target164DyContainerOuterLength - target164DyContainerLidLength - target164DyContainerBottomLength;

    auto *target164DyContainerHolelessSolid = new G4Tubs("target164DyContainerHolelessSolid", 0, target164DyContainerOuterDiameter / 2., target164DyContainerOuterLength / 2., 0, twopi);
    auto *target164DyContainerHoleSolid = new G4Tubs("target164DyContainerHoleSolid", 0, target164DyContainerInnerDiameter / 2., target164DyContainerInnerLength / 2., 0, twopi);
    auto *target164DyContainerSolid = new G4SubtractionSolid("target164DyContainerSolid", target164DyContainerHolelessSolid, target164DyContainerHoleSolid, nullptr, G4ThreeVector(0, 0, -target164DyContainerBottomLength / 2. + target164DyContainerLidLength / 2.));
    auto *target164DyContainerLogical = new G4LogicalVolume(target164DyContainerSolid, nist->FindOrBuildMaterial("G4_POLYETHYLENE"), "target164DyContainerLogical");
    new G4PVPlacement(nullptr, G4ThreeVector(0, 0, -beamPipeZ), target164DyContainerLogical, "target164DyContainer", beamPipeVacuumLogical, false, 0);
    target164DyContainerLogical->SetVisAttributes(transparentGrey);

    // -------------------- Target material ----------------------------
    // Information from ELOG https://elog.ikp.physik.tu-darmstadt.de/cloverdrasi_2023/10

    const auto target164DyMass = 4.5595 * g;
    const auto target164DyDensity = target164DyMass / (pi / 4. * target164DyContainerInnerDiameter * target164DyContainerInnerDiameter * 2. * target164DyContainerInnerLength);

    auto *target164DyEnrichedDy = new G4Element("target164DyEnrichedDy", "Dy164e", 4); // From Trace Sciences International Inc. Certificate of Analysis #248-3 ("assay")
    target164DyEnrichedDy->AddIsotope(new G4Isotope("161Dy", 66, 161), 0.52 * perCent);
    target164DyEnrichedDy->AddIsotope(new G4Isotope("162Dy", 66, 162), 0.67 * perCent);
    target164DyEnrichedDy->AddIsotope(new G4Isotope("163Dy", 66, 163), 2.71 * perCent);
    target164DyEnrichedDy->AddIsotope(new G4Isotope("164Dy", 66, 164), 96.00 * perCent);

    auto *target164DyMaterial = new G4Material("target164DyMaterial", target164DyDensity, 2);
    target164DyMaterial->AddElement(target164DyEnrichedDy, 2); // 2 Dy atoms in Dy(2)O(3)
    target164DyMaterial->AddElement(nist->FindOrBuildElement("O"), 3); // 3 O atoms in Dy(2)O(3)

    auto *target164DyMaterialSolid = new G4Tubs("target164DyMaterialSolid", 0, target164DyContainerInnerDiameter / 2., target164DyContainerInnerLength / 2., 0., twopi);
    auto *target164DyMaterialLogical = new G4LogicalVolume(target164DyMaterialSolid, target164DyMaterial, "target164DyMaterialLogical");
    new G4PVPlacement(nullptr, G4ThreeVector(0, 0, -target164DyContainerBottomLength / 2. + target164DyContainerLidLength / 2. - beamPipeZ), target164DyMaterialLogical, "target164DyMaterial", beamPipeVacuumLogical, false, 0);
    target164DyMaterialLogical->SetVisAttributes(yellow);

    auto *target164DyMaterialIrradiatedSolid = new G4Tubs("target164DyMaterialIrradiatedSolid", 0, std::min(beamDiameterAtTargetPos, target164DyContainerInnerDiameter) / 2., target164DyContainerInnerLength / 2., 0., twopi);
    auto *target164DyMaterialIrradiatedLogical = new G4LogicalVolume(target164DyMaterialIrradiatedSolid, target164DyMaterial, "target164DyMaterialIrradiatedLogical");
    new G4PVPlacement(nullptr, G4ThreeVector(0, 0, 0), target164DyMaterialIrradiatedLogical, "target164DyMaterialIrradiated", target164DyMaterialLogical, false, 0);
    target164DyMaterialIrradiatedLogical->SetVisAttributes(orange);

  } else if (TARGET == "140Ce") {

    // -------------- Target container holder -----------------
    // Information from ELOG https://elog.ikp.physik.tu-darmstadt.de/cloverdrasi_2023/17

    const auto target140CeContainerHolderBigRingOuterDiameter = 38.3 * mm;
    const auto target140CeContainerHolderBigRingInnerDiameter = 34.3 * mm;
    const auto target140CeContainerHolderBigRingLength = 12. * mm;

    const auto target140CeContainerHolderSmallRingOuterDiameter = 20. * mm;
    const auto target140CeContainerHolderSmallRingInnerDiameter = 16.16 * mm;
    const auto target140CeContainerHolderSmallRingLength = 6.5 * mm;

    const auto target140CeContainerHolderCrossWidth = 42. * mm;
    const auto target140CeContainerHolderCrossHeight = 38. * mm;
    const auto target140CeContainerHolderCrossThickness = 3. * mm;
    const auto target140CeContainerHolderCrossLength = target140CeContainerHolderSmallRingLength;

    auto *target140CeContainerHolderBigRingSolid = new G4Tubs("target140CeContainerHolderBigRingSolid", target140CeContainerHolderBigRingInnerDiameter / 2., target140CeContainerHolderBigRingOuterDiameter / 2., target140CeContainerHolderBigRingLength / 2., 0., twopi);
    auto *target140CeContainerHolderSmallRingSolid = new G4Tubs("target140CeContainerHolderSmallRingSolid", target140CeContainerHolderSmallRingInnerDiameter / 2., target140CeContainerHolderSmallRingOuterDiameter / 2., target140CeContainerHolderSmallRingLength / 2., 0., twopi);
    auto *target140CeContainerHolderBothRingsSolid = new G4UnionSolid("target140CeContainerHolderBothRingsSolid", target140CeContainerHolderBigRingSolid, target140CeContainerHolderSmallRingSolid, nullptr, G4ThreeVector(0, 0, target140CeContainerHolderBigRingLength / 2. - target140CeContainerHolderSmallRingLength / 2.));

    auto *target140CeContainerHolderCrossVertSolid = new G4Box("target140CeContainerHolderCrossSolid", target140CeContainerHolderCrossThickness / 2., target140CeContainerHolderCrossHeight / 2., target140CeContainerHolderCrossLength / 2.);
    auto *target140CeContainerHolderCrossHoriSolid = new G4Box("target140CeContainerHolderCrossSolid", target140CeContainerHolderCrossWidth / 2., target140CeContainerHolderCrossThickness / 2., target140CeContainerHolderCrossLength / 2.);
    auto *target140CeContainerHolderCrossJoinedSolid = new G4UnionSolid("target140CeContainerHolderCrossJoinedSolid", target140CeContainerHolderCrossVertSolid, target140CeContainerHolderCrossHoriSolid);
    auto *target140CeContainerHolderCrossCut = new G4Tubs("target140CeContainerHolderCrossCut", 0, target140CeContainerHolderSmallRingInnerDiameter / 2., target140CeContainerHolderCrossLength / 2. + subtractionSolidBuffer, 0, twopi);
    auto *target140CeContainerHolderCrossSolid = new G4SubtractionSolid("target140CeContainerHolderCrossSolid", target140CeContainerHolderCrossJoinedSolid, target140CeContainerHolderCrossCut);

    auto *target140CeContainerHolderSolid = new G4UnionSolid("target140CeContainerHolderSolid", target140CeContainerHolderBothRingsSolid, target140CeContainerHolderCrossSolid, nullptr, G4ThreeVector(0, 0, target140CeContainerHolderBigRingLength / 2. - target140CeContainerHolderCrossLength / 2.));

    auto *target140CeContainerHolderLogical = new G4LogicalVolume(target140CeContainerHolderSolid, nist->FindOrBuildMaterial("G4_POLYETHYLENE"), "target140CeContainerHolderLogical");
    new G4PVPlacement(nullptr, G4ThreeVector(0, 0, -beamPipeZ), target140CeContainerHolderLogical, "target140CeContainerHolder", beamPipeVacuumLogical, false, 0);
    target140CeContainerHolderLogical->SetVisAttributes(transparentGrey);

    // ---------------- Target container ----------------------
    // Information from ELOG https://elog.ikp.physik.tu-darmstadt.de/cloverdrasi_2023/11

    const auto target140CeContainerOuterDiameter = 16. * mm;
    const auto target140CeContainerInnerDiameter = 13. * mm;
    const auto target140CeContainerOuterLength = 18. * mm;
    const auto target140CeContainerLidLength = 1.5 * mm;
    const auto target140CeContainerBottomLength = 1 * mm;
    const auto target140CeContainerInnerLength = target140CeContainerOuterLength - target140CeContainerLidLength - target140CeContainerBottomLength;

    auto *target140CeContainerHolelessSolid = new G4Tubs("target140CeContainerHolelessSolid", 0, target140CeContainerOuterDiameter / 2., target140CeContainerOuterLength / 2., 0, twopi);
    auto *target140CeContainerHoleSolid = new G4Tubs("target140CeContainerHoleSolid", 0, target140CeContainerInnerDiameter / 2., target140CeContainerInnerLength / 2., 0, twopi);
    auto *target140CeContainerSolid = new G4SubtractionSolid("target140CeContainerSolid", target140CeContainerHolelessSolid, target140CeContainerHoleSolid, nullptr, G4ThreeVector(0, 0, -target140CeContainerBottomLength / 2. + target140CeContainerLidLength / 2.));
    auto *target140CeContainerLogical = new G4LogicalVolume(target140CeContainerSolid, nist->FindOrBuildMaterial("G4_POLYETHYLENE"), "target140CeContainerLogical");
    new G4PVPlacement(nullptr, G4ThreeVector(0, 0, -beamPipeZ), target140CeContainerLogical, "target140CeContainer", beamPipeVacuumLogical, false, 0);
    target140CeContainerLogical->SetVisAttributes(transparentGrey);

    // -------------------- Target material ----------------------------
    // Information from ELOG https://elog.ikp.physik.tu-darmstadt.de/cloverdrasi_2023/11

    const auto target140CeMass = 2.3090 * g;
    const auto target140CeDensity = target140CeMass / (pi / 4. * target140CeContainerInnerDiameter * target140CeContainerInnerDiameter * 2. * target140CeContainerInnerLength);

    auto *target140CeEnrichedCe = new G4Element("target140CeEnrichedDy", "Ce140e", 2); // FromChemotrade Certificate Analysis 58-02-140-1314
    target140CeEnrichedCe->AddIsotope(new G4Isotope("140Ce", 58, 140), 99.5 * perCent);
    target140CeEnrichedCe->AddIsotope(new G4Isotope("142Ce", 58, 140), 0.5 * perCent);

    auto *target140CeMaterial = new G4Material("target140CeMaterial", target140CeDensity, 2);
    target140CeMaterial->AddElement(target140CeEnrichedCe, 1); // 1 Ce atom in Ce(1)O(2)
    target140CeMaterial->AddElement(nist->FindOrBuildElement("O"), 2); // 2 O atoms in Ce(1)O(2)

    auto *target140CeMaterialSolid = new G4Tubs("target140CeMaterialSolid", 0, target140CeContainerInnerDiameter / 2., target140CeContainerInnerLength / 2., 0., twopi);
    auto *target140CeMaterialLogical = new G4LogicalVolume(target140CeMaterialSolid, target140CeMaterial, "target140CeMaterialLogical");
    new G4PVPlacement(nullptr, G4ThreeVector(0, 0, -target140CeContainerBottomLength / 2. + target140CeContainerLidLength / 2. - beamPipeZ), target140CeMaterialLogical, "target140CeMaterial", beamPipeVacuumLogical, false, 0);
    target140CeMaterialLogical->SetVisAttributes(yellow);

    auto *target140CeMaterialIrradiatedSolid = new G4Tubs("target140CeMaterialIrradiatedSolid", 0, std::min(beamDiameterAtTargetPos, target140CeContainerInnerDiameter) / 2., target140CeContainerInnerLength / 2., 0., twopi);
    auto *target140CeMaterialIrradiatedLogical = new G4LogicalVolume(target140CeMaterialIrradiatedSolid, target140CeMaterial, "target140CeMaterialIrradiatedLogical");
    new G4PVPlacement(nullptr, G4ThreeVector(0, 0, 0), target140CeMaterialIrradiatedLogical, "target140CeMaterialIrradiated", target140CeMaterialLogical, false, 0);
    target140CeMaterialIrradiatedLogical->SetVisAttributes(orange);

  } else if (TARGET == "natC") {
    // Information from ELOG https://elog.ikp.physik.tu-darmstadt.de/cloverdrasi_2023/15

    // ----------------- Target holder -------------------
    const auto targetNatCHolderOuterDiameter = 38.3 * mm;
    const auto targetNatCHolderInnerDiameter = 35.3 * mm;
    const auto targetNatCHolderLength = 12. * mm;

    auto *targetNatCHolderSolid = new G4Tubs("targetNatCHolderSolid", targetNatCHolderInnerDiameter / 2., targetNatCHolderOuterDiameter / 2., targetNatCHolderLength / 2., 0., twopi);
    auto *targetNatCHolderLogical = new G4LogicalVolume(targetNatCHolderSolid, nist->FindOrBuildMaterial("G4_Fe"), "targetNatCHolderLogical");
    new G4PVPlacement(nullptr, G4ThreeVector(0, 0, -beamPipeZ), targetNatCHolderLogical, "targetNatCHolder", beamPipeVacuumLogical, false, 0);
    targetNatCHolderLogical->SetVisAttributes(transparentGrey);

    // ------------------ Target -------------------------
    const auto targetNatCLength = 5. * mm;
    const auto targetNatCDiameter = 30. * mm;

    const auto targetNatCMass = 6.4548 * g;
    const auto targetNatCDensity = targetNatCMass / (pi / 4. * targetNatCDiameter * targetNatCDiameter * targetNatCLength);
    auto *targetNatCMaterial = new G4Material("targetNatCMaterial", targetNatCDensity, nist->FindOrBuildMaterial("G4_GRAPHITE"));

    auto *targetNatCMaterialSolid = new G4Tubs("targetNatCMaterialSolid", 0, targetNatCDiameter / 2., targetNatCLength / 2., 0., twopi);
    auto *targetNatCMaterialLogical = new G4LogicalVolume(targetNatCMaterialSolid, targetNatCMaterial, "targetNatCMaterialLogical");
    new G4PVPlacement(nullptr, G4ThreeVector(0, 0, -beamPipeZ), targetNatCMaterialLogical, "targetNatCMaterial", beamPipeVacuumLogical, false, 0);
    targetNatCMaterialLogical->SetVisAttributes(yellow);

    auto *targetNatCMaterialIrradiatedSolid = new G4Tubs("targetNatCMaterialIrradiatedSolid", 0, std::min(beamDiameterAtTargetPos, targetNatCDiameter) / 2., targetNatCLength / 2., 0., twopi);
    auto *targetNatCMaterialIrradiatedLogical = new G4LogicalVolume(targetNatCMaterialIrradiatedSolid, targetNatCMaterial, "targetNatCMaterialIrradiatedLogical");
    new G4PVPlacement(nullptr, G4ThreeVector(0, 0, 0), targetNatCMaterialIrradiatedLogical, "targetNatCMaterialIrradiated", targetNatCMaterialLogical, false, 0);
    targetNatCMaterialIrradiatedLogical->SetVisAttributes(orange);

  } else if (TARGET == "natSi") {
    // Information from ELOG https://elog.ikp.physik.tu-darmstadt.de/cloverdrasi_2023/13

    // -------------- Target container holder -----------------
    // Information from ELOG https://elog.ikp.physik.tu-darmstadt.de/cloverdrasi_2023/17

    const auto targetNatSiHolderBigRingOuterDiameter = 38.3 * mm;
    const auto targetNatSiHolderBigRingInnerDiameter = 34.3 * mm;
    const auto targetNatSiHolderBigRingLength = 5. * mm;

    const auto targetNatSiHolderSmallRingOuterDiameter = 20.9 * mm;
    const auto targetNatSiHolderSmallRingInnerDiameter = 17.06 * mm;
    const auto targetNatSiHolderSmallRingLength = 5. * mm;

    const auto targetNatSiHolderCrossWidth = 42. * mm;
    const auto targetNatSiHolderCrossHeight = 38. * mm;
    const auto targetNatSiHolderCrossThickness = 3. * mm;
    const auto targetNatSiHolderCrossLength = 5. * mm;

    auto *targetNatSiHolderBigRingSolid = new G4Tubs("targetNatSiHolderBigRingSolid", targetNatSiHolderBigRingInnerDiameter / 2., targetNatSiHolderBigRingOuterDiameter / 2., targetNatSiHolderBigRingLength / 2., 0., twopi);
    auto *targetNatSiHolderSmallRingSolid = new G4Tubs("targetNatSiHolderSmallRingSolid", targetNatSiHolderSmallRingInnerDiameter / 2., targetNatSiHolderSmallRingOuterDiameter / 2., targetNatSiHolderSmallRingLength / 2., 0., twopi);
    auto *targetNatSiHolderBothRingsSolid = new G4UnionSolid("targetNatSiHolderBothRingsSolid", targetNatSiHolderBigRingSolid, targetNatSiHolderSmallRingSolid, nullptr, G4ThreeVector(0, 0, targetNatSiHolderBigRingLength / 2. - targetNatSiHolderSmallRingLength / 2.));

    auto *targetNatSiHolderCrossVertSolid = new G4Box("targetNatSiHolderCrossSolid", targetNatSiHolderCrossThickness / 2., targetNatSiHolderCrossHeight / 2., targetNatSiHolderCrossLength / 2.);
    auto *targetNatSiHolderCrossHoriSolid = new G4Box("targetNatSiHolderCrossSolid", targetNatSiHolderCrossWidth / 2., targetNatSiHolderCrossThickness / 2., targetNatSiHolderCrossLength / 2.);
    auto *targetNatSiHolderCrossJoinedSolid = new G4UnionSolid("targetNatSiHolderCrossJoinedSolid", targetNatSiHolderCrossVertSolid, targetNatSiHolderCrossHoriSolid);
    auto *targetNatSiHolderCrossCut = new G4Tubs("targetNatSiHolderCrossCut", 0, targetNatSiHolderSmallRingInnerDiameter / 2., targetNatSiHolderCrossLength / 2. + subtractionSolidBuffer, 0, twopi);
    auto *targetNatSiHolderCrossSolid = new G4SubtractionSolid("targetNatSiHolderCrossSolid", targetNatSiHolderCrossJoinedSolid, targetNatSiHolderCrossCut);

    auto *targetNatSiHolderSolid = new G4UnionSolid("targetNatSiHolderSolid", targetNatSiHolderBothRingsSolid, targetNatSiHolderCrossSolid, nullptr, G4ThreeVector(0, 0, targetNatSiHolderBigRingLength / 2. - targetNatSiHolderCrossLength / 2.));

    auto *targetNatSiHolderLogical = new G4LogicalVolume(targetNatSiHolderSolid, nist->FindOrBuildMaterial("G4_POLYETHYLENE"), "targetNatSiHolderLogical");
    new G4PVPlacement(nullptr, G4ThreeVector(0, 0, -beamPipeZ), targetNatSiHolderLogical, "targetNatSiHolder", beamPipeVacuumLogical, false, 0);
    targetNatSiHolderLogical->SetVisAttributes(transparentGrey);

    // ------------------ Target -------------------------
    const auto targetNatSiLength = 5.02 * mm;
    const auto targetNatSiDiameter = 16.74 * mm;

    const auto targetNatSiMass = 2.55719 * g;
    const auto targetNatSiDensity = targetNatSiMass / (pi / 4. * targetNatSiDiameter * targetNatSiDiameter * targetNatSiLength);
    auto *targetNatSiMaterial = new G4Material("targetNatSiMaterial", targetNatSiDensity, nist->FindOrBuildMaterial("G4_GRAPHITE"));

    auto *targetNatSiMaterialSolid = new G4Tubs("targetNatSiMaterialSolid", 0, targetNatSiDiameter / 2., targetNatSiLength / 2., 0., twopi);
    auto *targetNatSiMaterialLogical = new G4LogicalVolume(targetNatSiMaterialSolid, targetNatSiMaterial, "targetNatSiMaterialLogical");
    new G4PVPlacement(nullptr, G4ThreeVector(0, 0, -beamPipeZ), targetNatSiMaterialLogical, "targetNatSiMaterial", beamPipeVacuumLogical, false, 0);
    targetNatSiMaterialLogical->SetVisAttributes(yellow);

    auto *targetNatSiMaterialIrradiatedSolid = new G4Tubs("targetNatSiMaterialIrradiatedSolid", 0, std::min(beamDiameterAtTargetPos, targetNatSiDiameter) / 2., targetNatSiLength / 2., 0., twopi);
    auto *targetNatSiMaterialIrradiatedLogical = new G4LogicalVolume(targetNatSiMaterialIrradiatedSolid, targetNatSiMaterial, "targetNatSiMaterialIrradiatedLogical");
    new G4PVPlacement(nullptr, G4ThreeVector(0, 0, 0), targetNatSiMaterialIrradiatedLogical, "targetNatSiMaterialIrradiated", targetNatSiMaterialLogical, false, 0);
    targetNatSiMaterialIrradiatedLogical->SetVisAttributes(orange);

  } else if (TARGET == "None") {

  } else {
    G4cerr << "ERROR: Unknown TARGET '" << TARGET << "' was requested for the DetectorConstruction! Aborting..." << G4endl;
    throw std::exception();
  }

  return worldPhysical;
}

void DetectorConstruction::ConstructSDandField() {
  int detIDNo = 0;
  for (auto det_pos : labr_positions) {
    detIDNo++;
    auto detName = det_pos.id;
    EnergyDepositionSD *sensitiveDet = new EnergyDepositionSD(detName, detName);
    G4SDManager::GetSDMpointer()->AddNewDetector(sensitiveDet);
    sensitiveDet->SetDetectorID(detIDNo);
    SetSensitiveDetector(detName, sensitiveDet, true);
  }
  for (auto det_pos : cebr_positions) {
    detIDNo++;
    auto detName = det_pos.id;
    EnergyDepositionSD *sensitiveDet = new EnergyDepositionSD(detName, detName);
    G4SDManager::GetSDMpointer()->AddNewDetector(sensitiveDet);
    sensitiveDet->SetDetectorID(detIDNo);
    SetSensitiveDetector(detName, sensitiveDet, true);
  }
  for (auto det_pos : hpge_positions) {
    detIDNo++;
    auto detName = det_pos.id;
    EnergyDepositionSD *sensitiveDet = new EnergyDepositionSD(detName, detName);
    G4SDManager::GetSDMpointer()->AddNewDetector(sensitiveDet);
    sensitiveDet->SetDetectorID(detIDNo);
    SetSensitiveDetector(detName, sensitiveDet, true);
  }
  Max_Sensitive_Detector_ID = detIDNo; // Necessary for EVENT_EVENTWISE output mode
}
