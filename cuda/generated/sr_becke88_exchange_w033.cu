
// excgrid codegen source: the short-range Becke 1988 GGA exchange at omega = 0.33
// bohr^-1, the short-range partner of CAM-B3LYP.  Iikura, Tsuneda, Yanai, Hirao,
// J. Chem. Phys. 115, 3540 (2001); attenuation function of Tawada et al.,
// J. Chem. Phys. 120, 8425 (2004).
//   e_sigma = rho^(4/3) g(x) F(a),  g the B88 exchange factor, K = -2 g,
//   k = sqrt(9 pi / K) rho^(1/3),  a = omega / (2 k),
//   F(a) = 1 - (8/3) a [sqrt(pi) erf(1/(2a)) + (2a - 4a^3) exp(-1/(4a^2)) - 3a + 4a^3].
// Spin-separable: each channel branches on its own a.  The closed form cancels
// for a >= 1 (low density), so that branch uses the exact t = 1/(2a) series.

// Auto-generated file, do not modify
#include "excgrid/kernel.hpp"

// The excgrid GGA SPIN-PIECEWISE kernel skeleton (fresh authorship; BSD-3-Clause).
// A spin-piecewise kernel is a short-range exchange whose two spin channels branch
// independently: the energy is e_alpha(rhoA, sigmaAa) + e_beta(rhoB, sigmaBb), each
// channel carrying its own if/else over two branch bodies.  The cross-spin
// derivatives are identically zero, so a channel writes only its own entries of
// the GGA 15-entry second-derivative matrix and 35-entry third-derivative tensor.
// It also emits the functional's SECOND- and THIRD-DERIVATIVE tiers: one
// function each, filling the contract's materialised matrix and symmetric
// third tensor from the same expressions as the kernel.
// The matrix is the contract's upper triangle, row-major over the five
// components the kernel takes, in identifier order - the GGA tier's whole
// span.  A spin channel fills only its own rows and columns; the cross-spin
// entries are exact zeros.
// The banner and the kernel.hpp include are emitted by the calling .ey, which
// always precedes this skeleton, so they are not repeated here.

#include "excgrid/internal/asinh_over_x.hpp"
#include "excgrid/internal/sr_b88_sigma.hpp"
#include "excgrid/internal/xc_math.hpp"
#include "excgrid/xc_device_qualifiers.hpp"

#include <cmath>
#include <limits>

namespace excgrid::device::kernels {

EXCGRID_HD XcKernelValue
SrBecke88ExchangeW033(double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb) {
    (void)sigmaAb;

    constexpr double eps = std::numeric_limits<double>::epsilon();
    [[maybe_unused]] constexpr double Pi = 3.14159265358979323846;
    [[maybe_unused]] constexpr double SigmaGuard = 1e-300;

    XcKernelValue result;

    if (rhoA + rhoB < 2. * eps)
    {
        return result;
    }

    if (0.33 /
            (2. *
             xc_math::sqrt(
                 9. * Pi /
                 (3. * xc_math::pow(3. / (4. * Pi), 1. / 3.) +
                  0.0084 *
                      xc_math::pow(xc_math::sqrt(sigmaAa) / xc_math::pow(rhoA + 1e-16, 4. / 3.),
                                   2) /
                      (xc_math::log(
                           xc_math::sqrt(sigmaAa) / xc_math::pow(rhoA + 1e-16, 4. / 3.) +
                           xc_math::sqrt(xc_math::pow(xc_math::sqrt(sigmaAa) /
                                                          xc_math::pow(rhoA + 1e-16, 4. / 3.),
                                                      2) +
                                         1.)) *
                           0.0252 * xc_math::sqrt(sigmaAa) / xc_math::pow(rhoA + 1e-16, 4. / 3.) +
                       1.))) *
             xc_math::pow(rhoA + 1e-16, 1. / 3.)) <
        1.)
    {
        const double C1480 = 4. * Pi;
        const double C1481 = 9. * Pi;
        const double C1482 = rhoA + 1e-16;
        const double C1483 = 1. / 3.;
        const double C1484 = 4. / 3.;
        const double C1485 = xc_math::sqrt(sigmaAa);
        const double C1486 = 0.0252 * C1485;
        const double C1487 = 3. / C1480;
        const double C1488 = xc_math::pow(C1482, C1483);
        const double C1489 = xc_math::pow(C1482, C1484);
        const double C1490 = C1485 / C1489;
        const double C1491 = xc_math::pow(C1487, C1483);
        const double C1492 = 3. * C1491;
        const double C1493 = xc_math::pow(C1490, 2);
        const double C1494 = 0.0084 * C1493;
        const double C1495 = C1493 + 1.;
        const double C1496 = xc_math::sqrt(C1495);
        const double C1497 = C1490 + C1496;
        const double C1498 = xc_math::log(C1497);
        const double C1499 = C1498 * C1486;
        const double C1500 = C1499 / C1489;
        const double C1501 = C1500 + 1.;
        const double C1502 = C1494 / C1501;
        const double C1503 = C1492 + C1502;
        const double C1504 = C1481 / C1503;
        const double C1505 = xc_math::sqrt(C1504);
        const double C1506 = C1505 * C1488;
        const double C1507 = 2. * C1506;
        const double C1508 = 0.33 / C1507;
        const double C1509 = xc_math::pow(C1508, 3);
        const double C1510 = 4. * C1509;

        result.exc +=
            -xc_math::pow(rhoA, C1484) * (C1492 / 2. + 0.0042 * C1493 / C1501) *
            (1. -
             2.64 *
                 (((xc_math::sqrt(Pi) * xc_math::erf(C1507 / 0.66) +
                    (0.66 / C1507 - C1510) * xc_math::exp(-1. / (4. * xc_math::pow(C1508, 2)))) -
                   0.99 / C1507) +
                  C1510) /
                 (6. * C1506));

        const double C1512 = 0.0042 * C1493;
        const double C1513 = 2 * C1496;
        const double C1514 = 2 * C1505;
        const double C1515 = 4. * C1488;
        const double C1516 = 6. * C1506;
        const double C1517 = C1488 * sigmaAa;
        const double C1518 = -2. / 3.;
        const double C1519 = 0.66 / C1507;
        const double C1520 = 0.99 / C1507;
        const double C1521 = 8. / 3.;
        const double C1522 = C1492 / 2.;
        const double C1523 = C1507 / 0.66;
        const double C1524 = xc_math::sqrt(Pi);
        const double C1525 = xc_math::pow(C1501, 2);
        const double C1526 = xc_math::pow(C1503, 2);
        const double C1527 = xc_math::pow(C1507, 2);
        const double C1528 = xc_math::pow(C1508, 2);
        const double C1529 = xc_math::pow(rhoA, C1484);
        const double C1530 = -8. * C1517;
        const double C1531 = -0.0672 * C1517;
        const double C1532 = 4. * C1528;
        const double C1533 = C1485 * C1515;
        const double C1534 = C1499 * C1515;
        const double C1535 = C1526 * C1514;
        const double C1536 = C1519 - C1510;
        const double C1537 = C1512 / C1501;
        const double C1538 = xc_math::erf(C1523);
        const double C1539 = xc_math::pow(C1482, C1518);
        const double C1540 = xc_math::pow(C1482, C1521);
        const double C1541 = 3. * C1540;
        const double C1542 = C1501 * C1531;
        const double C1543 = C1505 * C1539;
        const double C1544 = C1524 * C1538;
        const double C1545 = C1525 * C1535;
        const double C1546 = C1522 + C1537;
        const double C1547 = -1. / C1532;
        const double C1548 = C1534 / 3.;
        const double C1549 = C1489 * C1541;
        const double C1550 = C1533 / C1541;
        const double C1551 = C1543 / 3.;
        const double C1552 = xc_math::exp(C1547);
        const double C1553 = C1536 * C1552;
        const double C1554 = C1549 * C1513;
        const double C1555 = C1542 / C1549;
        const double C1556 = C1544 + C1553;
        const double C1557 = C1530 / C1554;
        const double C1558 = C1556 - C1520;
        const double C1559 = C1557 - C1550;
        const double C1560 = C1485 * C1559;
        const double C1561 = C1558 + C1510;
        const double C1562 = 0.0252 * C1560;
        const double C1563 = C1489 * C1562;
        const double C1564 = C1563 / C1497;
        const double C1565 = C1564 - C1548;
        const double C1566 = C1493 * C1565;
        const double C1567 = 0.0084 * C1566;
        const double C1568 = C1567 / C1540;
        const double C1569 = C1555 - C1568;
        const double C1570 = Pi * C1569;
        const double C1571 = 9. * C1570;
        const double C1572 = C1488 * C1571;
        const double C1573 = C1572 / C1545;
        const double C1574 = C1551 - C1573;
        const double C1575 = -1.98 * C1574;
        const double C1576 = C1528 * C1575;
        const double C1577 = 4. * C1576;
        const double C1578 = C1577 / C1527;

        result.vrhoA +=
            C1529 * C1546 *
                (6. * C1506 * 2.64 *
                     (((C1524 * xc_math::exp(-xc_math::pow(C1523, 2)) * 4. * C1574 /
                            (0.66 * C1524) +
                        (((-1.32 * C1574) / C1527 - C1578) * C1552 -
                         C1536 * C1552 * 1.7424 * C1574 /
                             (2. * C1506 * C1527 * xc_math::pow(C1532, 2)))) -
                       (-1.98 * C1574) / C1527) +
                      C1578) -
                 2.64 * C1561 * 6. * C1574) /
                xc_math::pow(C1516, 2) -
            (C1529 * (C1501 * -0.0336 * C1517 / C1549 - 0.0042 * C1566 / C1540) / C1525 +
             C1546 * 4. * xc_math::pow(rhoA, C1483) / 3.) *
                (1. - 2.64 * C1561 / C1516);

        const double C1580 = rhoA + 1e-16;
        const double C1581 = 1. / 3.;
        const double C1582 = 4. / 3.;
        const double C1583 = xc_math::sqrt(sigmaAa);
        const double C1584 = xc_math::pow(C1580, C1582);
        const double C1585 = C1583 / C1584;
        const double C1586 = excgrid::internal::AsinhOverX(C1585);
        const double C1587 = xc_math::pow(C1585, 2);
        const double C1588 = C1587 * C1586;
        const double C1589 = 0.0252 * C1588;
        const double C1590 = C1589 + 1.;

        result.vsigmaAa +=
            -excgrid::internal::SrB88B0(
                0.33 / (2. *
                        xc_math::sqrt(
                            9. * Pi /
                            (3. * xc_math::pow(3. / (4. * Pi), C1581) + 0.0084 * C1587 / C1590)) *
                        xc_math::pow(C1580, C1581))) *
            0.0042 * xc_math::pow(rhoA, C1582) *
            (2. * C1590 - 0.0252 * C1587 * (C1586 + 1. / xc_math::sqrt(C1587 + 1.))) /
            (xc_math::pow(C1590, 2) * 2. * xc_math::pow(C1580, 8. / 3.));
    } else
    {
        const double C1592 = 4. * Pi;
        const double C1593 = 9. * Pi;
        const double C1594 = rhoA + 1e-16;
        const double C1595 = 1. / 3.;
        const double C1596 = 4. / 3.;
        const double C1597 = xc_math::sqrt(sigmaAa);
        const double C1598 = 0.0252 * C1597;
        const double C1599 = 3. / C1592;
        const double C1600 = xc_math::pow(C1594, C1595);
        const double C1601 = xc_math::pow(C1594, C1596);
        const double C1602 = C1597 / C1601;
        const double C1603 = xc_math::pow(C1599, C1595);
        const double C1604 = 3. * C1603;
        const double C1605 = xc_math::pow(C1602, 2);
        const double C1606 = 0.0084 * C1605;
        const double C1607 = C1605 + 1.;
        const double C1608 = xc_math::sqrt(C1607);
        const double C1609 = C1602 + C1608;
        const double C1610 = xc_math::log(C1609);
        const double C1611 = C1610 * C1598;
        const double C1612 = C1611 / C1601;
        const double C1613 = C1612 + 1.;
        const double C1614 = C1606 / C1613;
        const double C1615 = C1604 + C1614;
        const double C1616 = C1593 / C1615;
        const double C1617 = xc_math::sqrt(C1616);
        const double C1618 = C1617 * C1600;
        const double C1619 = 2. * C1618;
        const double C1620 = C1619 / 0.66;

        result.exc += -xc_math::pow(rhoA, C1596) * (C1604 / 2. + 0.0042 * C1605 / C1613) *
                      (((((((((((xc_math::pow(C1620, 2) / 9. - xc_math::pow(C1620, 4) / 60.) +
                                xc_math::pow(C1620, 6) / 420.) -
                               xc_math::pow(C1620, 8) / 3240.) +
                              xc_math::pow(C1620, 10) / 27720.) -
                             xc_math::pow(C1620, 12) / 262080.) +
                            xc_math::pow(C1620, 14) / 2721600.) -
                           xc_math::pow(C1620, 16) / 30844800.) +
                          xc_math::pow(C1620, 18) / 379209600.) -
                         xc_math::pow(C1620, 20) / 5029516800.) +
                        xc_math::pow(C1620, 22) / 71610739200.) -
                       xc_math::pow(C1620, 24) / 1089728640000.);

        const double C1622 = 0.0042 * C1605;
        const double C1623 = 2 * C1608;
        const double C1624 = 2 * C1617;
        const double C1625 = 4. * C1600;
        const double C1626 = C1600 * sigmaAa;
        const double C1627 = -2. / 3.;
        const double C1628 = 8. / 3.;
        const double C1629 = C1604 / 2.;
        const double C1630 = xc_math::pow(C1613, 2);
        const double C1631 = xc_math::pow(C1615, 2);
        const double C1632 = xc_math::pow(rhoA, C1596);
        const double C1633 = -8. * C1626;
        const double C1634 = -0.0672 * C1626;
        const double C1635 = C1597 * C1625;
        const double C1636 = C1611 * C1625;
        const double C1637 = C1631 * C1624;
        const double C1638 = C1622 / C1613;
        const double C1639 = xc_math::pow(C1594, C1627);
        const double C1640 = xc_math::pow(C1594, C1628);
        const double C1641 = 3. * C1640;
        const double C1642 = C1613 * C1634;
        const double C1643 = C1617 * C1639;
        const double C1644 = C1630 * C1637;
        const double C1645 = C1629 + C1638;
        const double C1646 = C1636 / 3.;
        const double C1647 = C1601 * C1641;
        const double C1648 = C1635 / C1641;
        const double C1649 = C1643 / 3.;
        const double C1650 = C1647 * C1623;
        const double C1651 = C1642 / C1647;
        const double C1652 = C1633 / C1650;
        const double C1653 = C1652 - C1648;
        const double C1654 = C1597 * C1653;
        const double C1655 = 0.0252 * C1654;
        const double C1656 = C1601 * C1655;
        const double C1657 = C1656 / C1609;
        const double C1658 = C1657 - C1646;
        const double C1659 = C1605 * C1658;
        const double C1660 = 0.0084 * C1659;
        const double C1661 = C1660 / C1640;
        const double C1662 = C1651 - C1661;
        const double C1663 = Pi * C1662;
        const double C1664 = 9. * C1663;
        const double C1665 = C1600 * C1664;
        const double C1666 = C1665 / C1644;
        const double C1667 = C1649 - C1666;

        result.vrhoA +=
            -(C1632 * C1645 *
                  (((((((((((4. * C1667 * C1619 / 3.9204 -
                             xc_math::pow(C1620, 3) * 8. * C1667 / 0.396e2) +
                            xc_math::pow(C1620, 5) * 12. * C1667 / 0.2772e3) -
                           xc_math::pow(C1620, 7) * 16. * C1667 / 0.21384e4) +
                          xc_math::pow(C1620, 9) * 20. * C1667 / 0.182952e5) -
                         xc_math::pow(C1620, 11) * 24. * C1667 / 0.1729728e6) +
                        xc_math::pow(C1620, 13) * 28. * C1667 / 0.1796256e7) -
                       xc_math::pow(C1620, 15) * 32. * C1667 / 0.20357568e8) +
                      xc_math::pow(C1620, 17) * 36. * C1667 / 0.250278336e9) -
                     xc_math::pow(C1620, 19) * 40. * C1667 / 0.3319481088e10) +
                    xc_math::pow(C1620, 21) * 44. * C1667 / 0.47263087872e11) -
                   xc_math::pow(C1620, 23) * 48. * C1667 / 0.7192209024e12) +
              (C1632 * (C1613 * -0.0336 * C1626 / C1647 - 0.0042 * C1659 / C1640) / C1630 +
               C1645 * 4. * xc_math::pow(rhoA, C1595) / 3.) *
                  (((((((((((xc_math::pow(C1620, 2) / 9. - xc_math::pow(C1620, 4) / 60.) +
                            xc_math::pow(C1620, 6) / 420.) -
                           xc_math::pow(C1620, 8) / 3240.) +
                          xc_math::pow(C1620, 10) / 27720.) -
                         xc_math::pow(C1620, 12) / 262080.) +
                        xc_math::pow(C1620, 14) / 2721600.) -
                       xc_math::pow(C1620, 16) / 30844800.) +
                      xc_math::pow(C1620, 18) / 379209600.) -
                     xc_math::pow(C1620, 20) / 5029516800.) +
                    xc_math::pow(C1620, 22) / 71610739200.) -
                   xc_math::pow(C1620, 24) / 1089728640000.));

        const double C1669 = rhoA + 1e-16;
        const double C1670 = 1. / 3.;
        const double C1671 = 4. / 3.;
        const double C1672 = xc_math::sqrt(sigmaAa);
        const double C1673 = xc_math::pow(C1669, C1671);
        const double C1674 = C1672 / C1673;
        const double C1675 = excgrid::internal::AsinhOverX(C1674);
        const double C1676 = xc_math::pow(C1674, 2);
        const double C1677 = C1676 * C1675;
        const double C1678 = 0.0252 * C1677;
        const double C1679 = C1678 + 1.;

        result.vsigmaAa +=
            -excgrid::internal::SrB88B0(
                0.33 / (2. *
                        xc_math::sqrt(
                            9. * Pi /
                            (3. * xc_math::pow(3. / (4. * Pi), C1670) + 0.0084 * C1676 / C1679)) *
                        xc_math::pow(C1669, C1670))) *
            0.0042 * xc_math::pow(rhoA, C1671) *
            (2. * C1679 - 0.0252 * C1676 * (C1675 + 1. / xc_math::sqrt(C1676 + 1.))) /
            (xc_math::pow(C1679, 2) * 2. * xc_math::pow(C1669, 8. / 3.));
    }

    if (0.33 /
            (2. *
             xc_math::sqrt(
                 9. * Pi /
                 (3. * xc_math::pow(3. / (4. * Pi), 1. / 3.) +
                  0.0084 *
                      xc_math::pow(xc_math::sqrt(sigmaBb) / xc_math::pow(rhoB + 1e-16, 4. / 3.),
                                   2) /
                      (xc_math::log(
                           xc_math::sqrt(sigmaBb) / xc_math::pow(rhoB + 1e-16, 4. / 3.) +
                           xc_math::sqrt(xc_math::pow(xc_math::sqrt(sigmaBb) /
                                                          xc_math::pow(rhoB + 1e-16, 4. / 3.),
                                                      2) +
                                         1.)) *
                           0.0252 * xc_math::sqrt(sigmaBb) / xc_math::pow(rhoB + 1e-16, 4. / 3.) +
                       1.))) *
             xc_math::pow(rhoB + 1e-16, 1. / 3.)) <
        1.)
    {
        const double C1681 = 4. * Pi;
        const double C1682 = 9. * Pi;
        const double C1683 = rhoB + 1e-16;
        const double C1684 = 1. / 3.;
        const double C1685 = 4. / 3.;
        const double C1686 = xc_math::sqrt(sigmaBb);
        const double C1687 = 0.0252 * C1686;
        const double C1688 = 3. / C1681;
        const double C1689 = xc_math::pow(C1683, C1684);
        const double C1690 = xc_math::pow(C1683, C1685);
        const double C1691 = C1686 / C1690;
        const double C1692 = xc_math::pow(C1688, C1684);
        const double C1693 = 3. * C1692;
        const double C1694 = xc_math::pow(C1691, 2);
        const double C1695 = 0.0084 * C1694;
        const double C1696 = C1694 + 1.;
        const double C1697 = xc_math::sqrt(C1696);
        const double C1698 = C1691 + C1697;
        const double C1699 = xc_math::log(C1698);
        const double C1700 = C1699 * C1687;
        const double C1701 = C1700 / C1690;
        const double C1702 = C1701 + 1.;
        const double C1703 = C1695 / C1702;
        const double C1704 = C1693 + C1703;
        const double C1705 = C1682 / C1704;
        const double C1706 = xc_math::sqrt(C1705);
        const double C1707 = C1706 * C1689;
        const double C1708 = 2. * C1707;
        const double C1709 = 0.33 / C1708;
        const double C1710 = xc_math::pow(C1709, 3);
        const double C1711 = 4. * C1710;

        result.exc +=
            -xc_math::pow(rhoB, C1685) * (C1693 / 2. + 0.0042 * C1694 / C1702) *
            (1. -
             2.64 *
                 (((xc_math::sqrt(Pi) * xc_math::erf(C1708 / 0.66) +
                    (0.66 / C1708 - C1711) * xc_math::exp(-1. / (4. * xc_math::pow(C1709, 2)))) -
                   0.99 / C1708) +
                  C1711) /
                 (6. * C1707));

        const double C1713 = 0.0042 * C1694;
        const double C1714 = 2 * C1697;
        const double C1715 = 2 * C1706;
        const double C1716 = 4. * C1689;
        const double C1717 = 6. * C1707;
        const double C1718 = C1689 * sigmaBb;
        const double C1719 = -2. / 3.;
        const double C1720 = 0.66 / C1708;
        const double C1721 = 0.99 / C1708;
        const double C1722 = 8. / 3.;
        const double C1723 = C1693 / 2.;
        const double C1724 = C1708 / 0.66;
        const double C1725 = xc_math::sqrt(Pi);
        const double C1726 = xc_math::pow(C1702, 2);
        const double C1727 = xc_math::pow(C1704, 2);
        const double C1728 = xc_math::pow(C1708, 2);
        const double C1729 = xc_math::pow(C1709, 2);
        const double C1730 = xc_math::pow(rhoB, C1685);
        const double C1731 = -8. * C1718;
        const double C1732 = -0.0672 * C1718;
        const double C1733 = 4. * C1729;
        const double C1734 = C1686 * C1716;
        const double C1735 = C1700 * C1716;
        const double C1736 = C1727 * C1715;
        const double C1737 = C1720 - C1711;
        const double C1738 = C1713 / C1702;
        const double C1739 = xc_math::erf(C1724);
        const double C1740 = xc_math::pow(C1683, C1719);
        const double C1741 = xc_math::pow(C1683, C1722);
        const double C1742 = 3. * C1741;
        const double C1743 = C1702 * C1732;
        const double C1744 = C1706 * C1740;
        const double C1745 = C1725 * C1739;
        const double C1746 = C1726 * C1736;
        const double C1747 = C1723 + C1738;
        const double C1748 = -1. / C1733;
        const double C1749 = C1735 / 3.;
        const double C1750 = C1690 * C1742;
        const double C1751 = C1734 / C1742;
        const double C1752 = C1744 / 3.;
        const double C1753 = xc_math::exp(C1748);
        const double C1754 = C1737 * C1753;
        const double C1755 = C1750 * C1714;
        const double C1756 = C1743 / C1750;
        const double C1757 = C1745 + C1754;
        const double C1758 = C1731 / C1755;
        const double C1759 = C1757 - C1721;
        const double C1760 = C1758 - C1751;
        const double C1761 = C1686 * C1760;
        const double C1762 = C1759 + C1711;
        const double C1763 = 0.0252 * C1761;
        const double C1764 = C1690 * C1763;
        const double C1765 = C1764 / C1698;
        const double C1766 = C1765 - C1749;
        const double C1767 = C1694 * C1766;
        const double C1768 = 0.0084 * C1767;
        const double C1769 = C1768 / C1741;
        const double C1770 = C1756 - C1769;
        const double C1771 = Pi * C1770;
        const double C1772 = 9. * C1771;
        const double C1773 = C1689 * C1772;
        const double C1774 = C1773 / C1746;
        const double C1775 = C1752 - C1774;
        const double C1776 = -1.98 * C1775;
        const double C1777 = C1729 * C1776;
        const double C1778 = 4. * C1777;
        const double C1779 = C1778 / C1728;

        result.vrhoB +=
            C1730 * C1747 *
                (6. * C1707 * 2.64 *
                     (((C1725 * xc_math::exp(-xc_math::pow(C1724, 2)) * 4. * C1775 /
                            (0.66 * C1725) +
                        (((-1.32 * C1775) / C1728 - C1779) * C1753 -
                         C1737 * C1753 * 1.7424 * C1775 /
                             (2. * C1707 * C1728 * xc_math::pow(C1733, 2)))) -
                       (-1.98 * C1775) / C1728) +
                      C1779) -
                 2.64 * C1762 * 6. * C1775) /
                xc_math::pow(C1717, 2) -
            (C1730 * (C1702 * -0.0336 * C1718 / C1750 - 0.0042 * C1767 / C1741) / C1726 +
             C1747 * 4. * xc_math::pow(rhoB, C1684) / 3.) *
                (1. - 2.64 * C1762 / C1717);

        const double C1781 = rhoB + 1e-16;
        const double C1782 = 1. / 3.;
        const double C1783 = 4. / 3.;
        const double C1784 = xc_math::sqrt(sigmaBb);
        const double C1785 = xc_math::pow(C1781, C1783);
        const double C1786 = C1784 / C1785;
        const double C1787 = excgrid::internal::AsinhOverX(C1786);
        const double C1788 = xc_math::pow(C1786, 2);
        const double C1789 = C1788 * C1787;
        const double C1790 = 0.0252 * C1789;
        const double C1791 = C1790 + 1.;

        result.vsigmaBb +=
            -excgrid::internal::SrB88B0(
                0.33 / (2. *
                        xc_math::sqrt(
                            9. * Pi /
                            (3. * xc_math::pow(3. / (4. * Pi), C1782) + 0.0084 * C1788 / C1791)) *
                        xc_math::pow(C1781, C1782))) *
            0.0042 * xc_math::pow(rhoB, C1783) *
            (2. * C1791 - 0.0252 * C1788 * (C1787 + 1. / xc_math::sqrt(C1788 + 1.))) /
            (xc_math::pow(C1791, 2) * 2. * xc_math::pow(C1781, 8. / 3.));
    } else
    {
        const double C1793 = 4. * Pi;
        const double C1794 = 9. * Pi;
        const double C1795 = rhoB + 1e-16;
        const double C1796 = 1. / 3.;
        const double C1797 = 4. / 3.;
        const double C1798 = xc_math::sqrt(sigmaBb);
        const double C1799 = 0.0252 * C1798;
        const double C1800 = 3. / C1793;
        const double C1801 = xc_math::pow(C1795, C1796);
        const double C1802 = xc_math::pow(C1795, C1797);
        const double C1803 = C1798 / C1802;
        const double C1804 = xc_math::pow(C1800, C1796);
        const double C1805 = 3. * C1804;
        const double C1806 = xc_math::pow(C1803, 2);
        const double C1807 = 0.0084 * C1806;
        const double C1808 = C1806 + 1.;
        const double C1809 = xc_math::sqrt(C1808);
        const double C1810 = C1803 + C1809;
        const double C1811 = xc_math::log(C1810);
        const double C1812 = C1811 * C1799;
        const double C1813 = C1812 / C1802;
        const double C1814 = C1813 + 1.;
        const double C1815 = C1807 / C1814;
        const double C1816 = C1805 + C1815;
        const double C1817 = C1794 / C1816;
        const double C1818 = xc_math::sqrt(C1817);
        const double C1819 = C1818 * C1801;
        const double C1820 = 2. * C1819;
        const double C1821 = C1820 / 0.66;

        result.exc += -xc_math::pow(rhoB, C1797) * (C1805 / 2. + 0.0042 * C1806 / C1814) *
                      (((((((((((xc_math::pow(C1821, 2) / 9. - xc_math::pow(C1821, 4) / 60.) +
                                xc_math::pow(C1821, 6) / 420.) -
                               xc_math::pow(C1821, 8) / 3240.) +
                              xc_math::pow(C1821, 10) / 27720.) -
                             xc_math::pow(C1821, 12) / 262080.) +
                            xc_math::pow(C1821, 14) / 2721600.) -
                           xc_math::pow(C1821, 16) / 30844800.) +
                          xc_math::pow(C1821, 18) / 379209600.) -
                         xc_math::pow(C1821, 20) / 5029516800.) +
                        xc_math::pow(C1821, 22) / 71610739200.) -
                       xc_math::pow(C1821, 24) / 1089728640000.);

        const double C1823 = 0.0042 * C1806;
        const double C1824 = 2 * C1809;
        const double C1825 = 2 * C1818;
        const double C1826 = 4. * C1801;
        const double C1827 = C1801 * sigmaBb;
        const double C1828 = -2. / 3.;
        const double C1829 = 8. / 3.;
        const double C1830 = C1805 / 2.;
        const double C1831 = xc_math::pow(C1814, 2);
        const double C1832 = xc_math::pow(C1816, 2);
        const double C1833 = xc_math::pow(rhoB, C1797);
        const double C1834 = -8. * C1827;
        const double C1835 = -0.0672 * C1827;
        const double C1836 = C1798 * C1826;
        const double C1837 = C1812 * C1826;
        const double C1838 = C1832 * C1825;
        const double C1839 = C1823 / C1814;
        const double C1840 = xc_math::pow(C1795, C1828);
        const double C1841 = xc_math::pow(C1795, C1829);
        const double C1842 = 3. * C1841;
        const double C1843 = C1814 * C1835;
        const double C1844 = C1818 * C1840;
        const double C1845 = C1831 * C1838;
        const double C1846 = C1830 + C1839;
        const double C1847 = C1837 / 3.;
        const double C1848 = C1802 * C1842;
        const double C1849 = C1836 / C1842;
        const double C1850 = C1844 / 3.;
        const double C1851 = C1848 * C1824;
        const double C1852 = C1843 / C1848;
        const double C1853 = C1834 / C1851;
        const double C1854 = C1853 - C1849;
        const double C1855 = C1798 * C1854;
        const double C1856 = 0.0252 * C1855;
        const double C1857 = C1802 * C1856;
        const double C1858 = C1857 / C1810;
        const double C1859 = C1858 - C1847;
        const double C1860 = C1806 * C1859;
        const double C1861 = 0.0084 * C1860;
        const double C1862 = C1861 / C1841;
        const double C1863 = C1852 - C1862;
        const double C1864 = Pi * C1863;
        const double C1865 = 9. * C1864;
        const double C1866 = C1801 * C1865;
        const double C1867 = C1866 / C1845;
        const double C1868 = C1850 - C1867;

        result.vrhoB +=
            -(C1833 * C1846 *
                  (((((((((((4. * C1868 * C1820 / 3.9204 -
                             xc_math::pow(C1821, 3) * 8. * C1868 / 0.396e2) +
                            xc_math::pow(C1821, 5) * 12. * C1868 / 0.2772e3) -
                           xc_math::pow(C1821, 7) * 16. * C1868 / 0.21384e4) +
                          xc_math::pow(C1821, 9) * 20. * C1868 / 0.182952e5) -
                         xc_math::pow(C1821, 11) * 24. * C1868 / 0.1729728e6) +
                        xc_math::pow(C1821, 13) * 28. * C1868 / 0.1796256e7) -
                       xc_math::pow(C1821, 15) * 32. * C1868 / 0.20357568e8) +
                      xc_math::pow(C1821, 17) * 36. * C1868 / 0.250278336e9) -
                     xc_math::pow(C1821, 19) * 40. * C1868 / 0.3319481088e10) +
                    xc_math::pow(C1821, 21) * 44. * C1868 / 0.47263087872e11) -
                   xc_math::pow(C1821, 23) * 48. * C1868 / 0.7192209024e12) +
              (C1833 * (C1814 * -0.0336 * C1827 / C1848 - 0.0042 * C1860 / C1841) / C1831 +
               C1846 * 4. * xc_math::pow(rhoB, C1796) / 3.) *
                  (((((((((((xc_math::pow(C1821, 2) / 9. - xc_math::pow(C1821, 4) / 60.) +
                            xc_math::pow(C1821, 6) / 420.) -
                           xc_math::pow(C1821, 8) / 3240.) +
                          xc_math::pow(C1821, 10) / 27720.) -
                         xc_math::pow(C1821, 12) / 262080.) +
                        xc_math::pow(C1821, 14) / 2721600.) -
                       xc_math::pow(C1821, 16) / 30844800.) +
                      xc_math::pow(C1821, 18) / 379209600.) -
                     xc_math::pow(C1821, 20) / 5029516800.) +
                    xc_math::pow(C1821, 22) / 71610739200.) -
                   xc_math::pow(C1821, 24) / 1089728640000.));

        const double C1870 = rhoB + 1e-16;
        const double C1871 = 1. / 3.;
        const double C1872 = 4. / 3.;
        const double C1873 = xc_math::sqrt(sigmaBb);
        const double C1874 = xc_math::pow(C1870, C1872);
        const double C1875 = C1873 / C1874;
        const double C1876 = excgrid::internal::AsinhOverX(C1875);
        const double C1877 = xc_math::pow(C1875, 2);
        const double C1878 = C1877 * C1876;
        const double C1879 = 0.0252 * C1878;
        const double C1880 = C1879 + 1.;

        result.vsigmaBb +=
            -excgrid::internal::SrB88B0(
                0.33 / (2. *
                        xc_math::sqrt(
                            9. * Pi /
                            (3. * xc_math::pow(3. / (4. * Pi), C1871) + 0.0084 * C1877 / C1880)) *
                        xc_math::pow(C1870, C1871))) *
            0.0042 * xc_math::pow(rhoB, C1872) *
            (2. * C1880 - 0.0252 * C1877 * (C1876 + 1. / xc_math::sqrt(C1877 + 1.))) /
            (xc_math::pow(C1880, 2) * 2. * xc_math::pow(C1870, 8. / 3.));
    }

    return result;
}

EXCGRID_HD void SrBecke88ExchangeW033SecondDerivatives(
    double rhoA, double rhoB, double sigmaAa, double sigmaAb, double sigmaBb, double (&upper)[15]) {
    (void)sigmaAb;

    [[maybe_unused]] constexpr double Pi = 3.14159265358979323846;
    [[maybe_unused]] constexpr double SigmaGuard = 1e-300;

    if (rhoA + rhoB < 2. * std::numeric_limits<double>::epsilon())
    {
        return;
    }

    upper[0] = 0.;
    upper[1] = 0.;
    upper[2] = 0.;
    upper[3] = 0.;
    upper[4] = 0.;
    upper[5] = 0.;
    upper[6] = 0.;
    upper[7] = 0.;
    upper[8] = 0.;
    upper[9] = 0.;
    upper[10] = 0.;
    upper[11] = 0.;
    upper[12] = 0.;
    upper[13] = 0.;
    upper[14] = 0.;

    if (0.33 /
            (2. *
             xc_math::sqrt(
                 9. * Pi /
                 (3. * xc_math::pow(3. / (4. * Pi), 1. / 3.) +
                  0.0084 *
                      xc_math::pow(xc_math::sqrt(sigmaAa) / xc_math::pow(rhoA + 1e-16, 4. / 3.),
                                   2) /
                      (xc_math::log(
                           xc_math::sqrt(sigmaAa) / xc_math::pow(rhoA + 1e-16, 4. / 3.) +
                           xc_math::sqrt(xc_math::pow(xc_math::sqrt(sigmaAa) /
                                                          xc_math::pow(rhoA + 1e-16, 4. / 3.),
                                                      2) +
                                         1.)) *
                           0.0252 * xc_math::sqrt(sigmaAa) / xc_math::pow(rhoA + 1e-16, 4. / 3.) +
                       1.))) *
             xc_math::pow(rhoA + 1e-16, 1. / 3.)) <
        1.)
    {
        const double C52 = 4. * Pi;
        const double C53 = 9. * Pi;
        const double C54 = rhoA + 1e-16;
        const double C55 = 1. / 3.;
        const double C56 = 4. / 3.;
        const double C57 = xc_math::sqrt(sigmaAa);
        const double C58 = 0.0252 * C57;
        const double C59 = 3. / C52;
        const double C60 = xc_math::pow(C54, C55);
        const double C61 = xc_math::pow(C54, C56);
        const double C62 = C57 / C61;
        const double C63 = xc_math::pow(C59, C55);
        const double C64 = 3. * C63;
        const double C65 = xc_math::pow(C62, 2);
        const double C66 = 0.0084 * C65;
        const double C67 = C65 + 1.;
        const double C68 = xc_math::sqrt(C67);
        const double C69 = C62 + C68;
        const double C70 = xc_math::log(C69);
        const double C71 = C70 * C58;
        const double C72 = C71 / C61;
        const double C73 = C72 + 1.;
        const double C74 = C66 / C73;
        const double C75 = C64 + C74;
        const double C76 = C53 / C75;
        const double C77 = xc_math::sqrt(C76);
        const double C78 = C77 * C60;
        const double C79 = 2. * C78;
        const double C80 = 0.33 / C79;
        const double C81 = xc_math::pow(C80, 3);
        const double C82 = 4. * C81;
        const double C87 = 1;
        const double C88 = C55 * xc_math::pow(C54, C55 - 1) * C87;
        const double C89 = C56 * xc_math::pow(C54, C56 - 1) * C87;
        const double C90 = (-C89 * xc_math::sqrt(sigmaAa + SigmaGuard)) / xc_math::pow(C61, 2);
        const double C91 = 2 * C62 * C90;
        const double C92 = 0.0084 * C91;
        const double C93 = C91;
        const double C94 = C90 + C93 / (2 * xc_math::sqrt(C67));
        const double C95 = C94 / C69;
        const double C96 = C58 * C95;
        const double C97 = C96 / C61 - C89 * C71 / xc_math::pow(C61, 2);
        const double C98 = C97;
        const double C99 = C92 / C73 - C98 * C66 / xc_math::pow(C73, 2);
        const double C100 = C99;
        const double C101 = (-C100 * C53) / xc_math::pow(C75, 2);
        const double C102 = C101 * C60 / (2 * xc_math::sqrt(C76)) + xc_math::sqrt(C76) * C88;
        const double C103 = 2. * C102;
        const double C104 = -0.33 * C103 / xc_math::pow(C79, 2);
        const double C105 = 3 * xc_math::pow(C80, 2) * C104;
        const double C106 = 4. * C105;
        const double C125 = C55 * (C55 - 1) * xc_math::pow(C54, C55 - 2) * xc_math::pow(C87, 2);
        const double C126 = C56 * (C56 - 1) * xc_math::pow(C54, C56 - 2) * xc_math::pow(C87, 2);
        const double C127 =
            C89 * C89 * xc_math::sqrt(sigmaAa + SigmaGuard) * 2 * C61 / xc_math::pow(C61, 4) -
            C126 * xc_math::sqrt(sigmaAa + SigmaGuard) / xc_math::pow(C61, 2);
        const double C128 = 2 * xc_math::pow(C90, 2) + 2 * C62 * C127;
        const double C129 = 0.0084 * C128;
        const double C130 = C128;
        const double C131 =
            (C127 + C130 / (2 * xc_math::sqrt(C67))) -
            xc_math::pow(C93, 2) / (xc_math::sqrt(C67) * xc_math::pow(2 * xc_math::sqrt(C67), 2));
        const double C132 = C131 / C69 - xc_math::pow(C94, 2) / xc_math::pow(C69, 2);
        const double C133 = C58 * C132;
        const double C134 = ((C133 / C61 + ((-C96) / xc_math::pow(C61, 2) -
                                            (-C89 * C71 * 2 * C61) / xc_math::pow(C61, 4)) *
                                               C89) -
                             C126 * C71 / xc_math::pow(C61, 2)) -
                            C96 * C89 / xc_math::pow(C61, 2);
        const double C135 = C134;
        const double C136 = ((C129 / C73 + ((-C92) / xc_math::pow(C73, 2) -
                                            (-C98 * C66 * 2 * C73) / xc_math::pow(C73, 4)) *
                                               C98) -
                             C135 * C66 / xc_math::pow(C73, 2)) -
                            C92 * C98 / xc_math::pow(C73, 2);
        const double C137 = C136;
        const double C138 =
            C100 * C100 * C53 * 2 * C75 / xc_math::pow(C75, 4) - C137 * C53 / xc_math::pow(C75, 2);
        const double C139 =
            ((C138 * C60 + C88 * C101) / (2 * xc_math::sqrt(C76)) +
             (C88 / (2 * xc_math::sqrt(C76)) -
              C101 * C60 / (xc_math::sqrt(C76) * xc_math::pow(2 * xc_math::sqrt(C76), 2))) *
                 C101) +
            xc_math::sqrt(C76) * C125;
        const double C140 = 2. * C139;
        const double C141 = -0.33 * C140 / xc_math::pow(C79, 2) -
                            C103 * -0.33 * C103 * 2 * C79 / xc_math::pow(C79, 4);
        const double C142 = 6 * C80 * xc_math::pow(C104, 2) + 3 * xc_math::pow(C80, 2) * C141;
        const double C143 = 4. * C142;
        const double C144 = (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2)));
        const double C145 = (xc_math::sqrt(Pi) * xc_math::erf(C79 / 0.66) + C144) - 0.99 / C79;
        const double C146 = (1. - 2.64 * (C145 + C82) / (6. * C78)) * C56 *
                            xc_math::pow(rhoA, C56 - 1) * 0.0042 * C65;
        const double C147 = (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2)));
        const double C148 = (xc_math::sqrt(Pi) * xc_math::erf(C79 / 0.66) + C147) - 0.99 / C79;
        const double C149 =
            (1. - 2.64 * (C148 + C82) / (6. * C78)) * 0.0042 * C56 * xc_math::pow(rhoA, C56 - 1);
        const double C150 =
            C56 * (C56 - 1) * xc_math::pow(rhoA, C56 - 2) * (C64 / 2. + 0.0042 * C65 / C73);
        const double C151 = (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2)));
        const double C152 = (xc_math::sqrt(Pi) * xc_math::erf(C79 / 0.66) + C151) - 0.99 / C79;
        const double C153 = C91 * C149 / C73 + C150 * (1. - 2.64 * (C152 + C82) / (6. * C78));
        const double C154 = C56 * xc_math::pow(rhoA, C56 - 1) * (C64 / 2. + 0.0042 * C65 / C73);
        const double C155 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C79 / 0.66, 2)) /
                            (0.66 * xc_math::sqrt(Pi));
        const double C156 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))) / xc_math::pow(C79, 2);
        const double C157 = C154 * 2.64 * ((C155 + C156) - -0.99 / xc_math::pow(C79, 2));
        const double C158 = (C98 * C146 / xc_math::pow(C73, 2) - C153) + C103 * C157 / (6. * C78);
        const double C159 = C56 * xc_math::pow(rhoA, C56 - 1) * (C64 / 2. + 0.0042 * C65 / C73);
        const double C160 = C159 * 2.64 * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))));
        const double C161 = C56 * xc_math::pow(rhoA, C56 - 1) * (C64 / 2. + 0.0042 * C65 / C73);
        const double C162 =
            (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))) * -8. * C80;
        const double C163 =
            C104 * C161 * -2.64 * C162 / (xc_math::pow(4. * xc_math::pow(C80, 2), 2) * 6. * C78);
        const double C164 = C56 * xc_math::pow(rhoA, C56 - 1) * (C64 / 2. + 0.0042 * C65 / C73);
        const double C165 = (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2)));
        const double C166 = (xc_math::sqrt(Pi) * xc_math::erf(C79 / 0.66) + C165) - 0.99 / C79;
        const double C167 = C102 * C164 * 0.1584e2 * (C166 + C82) / xc_math::pow(6. * C78, 2);
        const double C168 = (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2)));
        const double C169 = (xc_math::sqrt(Pi) * xc_math::erf(C79 / 0.66) + C168) - 0.99 / C79;
        const double C170 =
            (1. - 2.64 * (C169 + C82) / (6. * C78)) * xc_math::pow(rhoA, C56) * 0.0042 * C65;
        const double C171 = (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2)));
        const double C172 = (xc_math::sqrt(Pi) * xc_math::erf(C79 / 0.66) + C171) - 0.99 / C79;
        const double C173 =
            C170 / xc_math::pow(C73, 2) - C102 * 0. * (C172 + C82) / xc_math::pow(6. * C78, 2);
        const double C174 = (((C158 + C106 * C160 / (6. * C78)) + C163) - C167) + C173 * C135;
        const double C175 = C56 * xc_math::pow(rhoA, C56 - 1) * (C64 / 2. + 0.0042 * C65 / C73);
        const double C176 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C79 / 0.66, 2)) /
                            (0.66 * xc_math::sqrt(Pi));
        const double C177 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))) / xc_math::pow(C79, 2);
        const double C178 = C175 * 2.64 * ((C176 + C177) - -0.99 / xc_math::pow(C79, 2));
        const double C179 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C79 / 0.66, 2)) /
                            (0.66 * xc_math::sqrt(Pi));
        const double C180 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))) / xc_math::pow(C79, 2);
        const double C181 =
            xc_math::pow(rhoA, C56) * 2.64 * ((C179 + C180) - -0.99 / xc_math::pow(C79, 2));
        const double C182 = C178 / (6. * C78) + C91 * 0.0042 * C181 / (6. * C78 * C73);
        const double C183 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C79 / 0.66, 2)) /
                            (0.66 * xc_math::sqrt(Pi));
        const double C184 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))) / xc_math::pow(C79, 2);
        const double C185 = xc_math::pow(rhoA, C56) * 0.0042 * C65 * 2.64 *
                            ((C183 + C184) - -0.99 / xc_math::pow(C79, 2));
        const double C186 = C182 - C98 * C185 / (6. * C78 * xc_math::pow(C73, 2));
        const double C187 = -2 * xc_math::exp(-xc_math::pow(C79 / 0.66, 2)) * 2 * C79;
        const double C188 = -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))) * 2 * C79;
        const double C189 =
            xc_math::sqrt(Pi) * C187 / (0.287496 * xc_math::sqrt(Pi)) - C188 / xc_math::pow(C79, 4);
        const double C190 = xc_math::pow(rhoA, C56) * (C64 / 2. + 0.0042 * C65 / C73) * 2.64 *
                            (C189 - (- -1.98 * C79) / xc_math::pow(C79, 4));
        const double C191 = 1.7424 * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))) * -8. * C80;
        const double C192 = xc_math::pow(rhoA, C56) * (C64 / 2. + 0.0042 * C65 / C73) * C191;
        const double C193 =
            xc_math::pow(C79, 2) * xc_math::pow(4. * xc_math::pow(C80, 2), 2) * 6. * C78;
        const double C194 = (C186 + C103 * C190 / (6. * C78)) + C104 * C192 / C193;
        const double C195 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C79 / 0.66, 2)) /
                            (0.66 * xc_math::sqrt(Pi));
        const double C196 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))) / xc_math::pow(C79, 2);
        const double C197 = xc_math::pow(rhoA, C56) * (C64 / 2. + 0.0042 * C65 / C73) * 0.1584e2 *
                            ((C195 + C196) - -0.99 / xc_math::pow(C79, 2));
        const double C198 = (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2)));
        const double C199 = (xc_math::sqrt(Pi) * xc_math::erf(C79 / 0.66) + C198) - 0.99 / C79;
        const double C200 = C102 * (C197 + 0. * (C199 + C82)) / xc_math::pow(6. * C78, 2);
        const double C201 = C56 * xc_math::pow(rhoA, C56 - 1) * (C64 / 2. + 0.0042 * C65 / C73);
        const double C202 = C201 * 2.64 * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))));
        const double C203 =
            xc_math::pow(rhoA, C56) * 2.64 * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))));
        const double C204 = C202 / (6. * C78) + C91 * 0.0042 * C203 / (6. * C78 * C73);
        const double C205 = xc_math::pow(rhoA, C56) * 0.0042 * C65 * 2.64 *
                            (1 - xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))));
        const double C206 = C204 - C98 * C205 / (6. * C78 * xc_math::pow(C73, 2));
        const double C207 = 2.64 * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))) * -8. * C80;
        const double C208 = xc_math::pow(rhoA, C56) * (C64 / 2. + 0.0042 * C65 / C73) * C207;
        const double C209 = C104 * C208 / (xc_math::pow(4. * xc_math::pow(C80, 2), 2) * 6. * C78);
        const double C210 = xc_math::pow(rhoA, C56) * (C64 / 2. + 0.0042 * C65 / C73) * 0.1584e2 *
                            (1 - xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))));
        const double C211 = (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2)));
        const double C212 = (xc_math::sqrt(Pi) * xc_math::erf(C79 / 0.66) + C211) - 0.99 / C79;
        const double C213 = C102 * (C210 + 0. * (C212 + C82)) / xc_math::pow(6. * C78, 2);
        const double C214 = (C174 + (C194 - C200) * C103) + ((C206 + C209) - C213) * C106;
        const double C215 = C56 * xc_math::pow(rhoA, C56 - 1) * (C64 / 2. + 0.0042 * C65 / C73);
        const double C216 =
            (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))) * -8. * C80;
        const double C217 =
            C215 * -2.64 * C216 / (xc_math::pow(4. * xc_math::pow(C80, 2), 2) * 6. * C78);
        const double C218 =
            (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))) * -8. * C80;
        const double C219 = C91 * 0.0042 * xc_math::pow(rhoA, C56) * -2.64 * C218 /
                            (xc_math::pow(4. * xc_math::pow(C80, 2), 2) * 6. * C78 * C73);
        const double C220 =
            (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))) * -8. * C80;
        const double C221 = C98 * xc_math::pow(rhoA, C56) * 0.0042 * C65 * -2.64 * C220;
        const double C222 =
            xc_math::pow(4. * xc_math::pow(C80, 2), 2) * 6. * C78 * xc_math::pow(C73, 2);
        const double C223 = 1.7424 * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))) * -8. * C80;
        const double C224 = xc_math::pow(rhoA, C56) * (C64 / 2. + 0.0042 * C65 / C73) * C223;
        const double C225 =
            xc_math::pow(4. * xc_math::pow(C80, 2), 2) * xc_math::pow(C79, 2) * 6. * C78;
        const double C226 = ((C217 + C219) - C221 / C222) + C103 * C224 / C225;
        const double C227 = 2.64 * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))) * -8. * C80;
        const double C228 = xc_math::pow(rhoA, C56) * (C64 / 2. + 0.0042 * C65 / C73) * C227;
        const double C229 = C106 * C228 / (xc_math::pow(4. * xc_math::pow(C80, 2), 2) * 6. * C78);
        const double C230 = C80 * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))) * -8. * C80;
        const double C231 = -8. * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))) +
                            8. * C230 / xc_math::pow(4. * xc_math::pow(C80, 2), 2);
        const double C232 = xc_math::pow(rhoA, C56) * (C64 / 2. + 0.0042 * C65 / C73) * -2.64 *
                            (0.66 / C79 - C82) * C231;
        const double C233 = xc_math::pow(4. * xc_math::pow(C80, 2), 2) * 6. * C78 * C104 * C232;
        const double C234 =
            (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))) * -8. * C80;
        const double C235 =
            xc_math::pow(rhoA, C56) * (C64 / 2. + 0.0042 * C65 / C73) * -2.64 * C234;
        const double C236 = C104 * C235 * 16. * C80 * 4. * xc_math::pow(C80, 2) * 6. * C78;
        const double C237 =
            (C233 - C236) / xc_math::pow(xc_math::pow(4. * xc_math::pow(C80, 2), 2) * 6. * C78, 2);
        const double C238 =
            (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))) * -8. * C80;
        const double C239 =
            xc_math::pow(rhoA, C56) * (C64 / 2. + 0.0042 * C65 / C73) * -0.1584e2 * C238;
        const double C240 = (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2)));
        const double C241 = (xc_math::sqrt(Pi) * xc_math::erf(C79 / 0.66) + C240) - 0.99 / C79;
        const double C242 =
            C102 * (C239 / xc_math::pow(4. * xc_math::pow(C80, 2), 2) + 0. * (C241 + C82));
        const double C243 = (((C226 + C229) + C237) - C242 / xc_math::pow(6. * C78, 2)) * C104;
        const double C244 = (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2)));
        const double C245 = (xc_math::sqrt(Pi) * xc_math::erf(C79 / 0.66) + C244) - 0.99 / C79;
        const double C246 = xc_math::pow(rhoA, C56) * 0.0042 * C65 * 0.1584e2 * (C245 + C82);
        const double C247 = C98 * C246 / (xc_math::pow(6. * C78, 2) * xc_math::pow(C73, 2));
        const double C248 = (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2)));
        const double C249 = (xc_math::sqrt(Pi) * xc_math::erf(C79 / 0.66) + C248) - 0.99 / C79;
        const double C250 = C91 * 0.0042 * xc_math::pow(rhoA, C56) * 0.1584e2 * (C249 + C82);
        const double C251 = C56 * xc_math::pow(rhoA, C56 - 1) * (C64 / 2. + 0.0042 * C65 / C73);
        const double C252 = (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2)));
        const double C253 = (xc_math::sqrt(Pi) * xc_math::erf(C79 / 0.66) + C252) - 0.99 / C79;
        const double C254 = C251 * 0.1584e2 * (C253 + C82) / xc_math::pow(6. * C78, 2);
        const double C255 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C79 / 0.66, 2)) /
                            (0.66 * xc_math::sqrt(Pi));
        const double C256 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))) / xc_math::pow(C79, 2);
        const double C257 = xc_math::pow(rhoA, C56) * (C64 / 2. + 0.0042 * C65 / C73) * 2.64 *
                            ((C255 + C256) - -0.99 / xc_math::pow(C79, 2));
        const double C258 = (C247 - (C250 / (xc_math::pow(6. * C78, 2) * C73) + C254)) -
                            6. * C103 * C257 / xc_math::pow(6. * C78, 2);
        const double C259 = xc_math::pow(rhoA, C56) * (C64 / 2. + 0.0042 * C65 / C73) * 2.64 *
                            (1 - xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))));
        const double C260 = C258 - 6. * C106 * C259 / xc_math::pow(6. * C78, 2);
        const double C261 =
            (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))) * -8. * C80;
        const double C262 =
            xc_math::pow(rhoA, C56) * (C64 / 2. + 0.0042 * C65 / C73) * -2.64 * C261;
        const double C263 = C104 * C262 * 6. * xc_math::pow(4. * xc_math::pow(C80, 2), 2);
        const double C264 =
            C263 / xc_math::pow(xc_math::pow(4. * xc_math::pow(C80, 2), 2) * 6. * C78, 2);
        const double C265 = (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2)));
        const double C266 = (xc_math::sqrt(Pi) * xc_math::erf(C79 / 0.66) + C265) - 0.99 / C79;
        const double C267 = (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2)));
        const double C268 = (xc_math::sqrt(Pi) * xc_math::erf(C79 / 0.66) + C267) - 0.99 / C79;
        const double C269 =
            xc_math::pow(rhoA, C56) * (C64 / 2. + 0.0042 * C65 / C73) * 0.1584e2 * (C268 + C82);
        const double C270 =
            xc_math::pow(6. * C78, 2) * C102 * 0. * (C266 + C82) - C102 * C269 * 72. * C78;
        const double C271 = ((C260 - C264) - C270 / xc_math::pow(6. * C78, 4)) * C102;
        const double C272 = (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2)));
        const double C273 = (xc_math::sqrt(Pi) * xc_math::erf(C79 / 0.66) + C272) - 0.99 / C79;
        const double C274 =
            (1. - 2.64 * (C273 + C82) / (6. * C78)) * 0.0042 * xc_math::pow(rhoA, C56);
        const double C275 = (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2)));
        const double C276 = (xc_math::sqrt(Pi) * xc_math::erf(C79 / 0.66) + C275) - 0.99 / C79;
        const double C277 =
            (1. - 2.64 * (C276 + C82) / (6. * C78)) * 0.0042 * C56 * xc_math::pow(rhoA, C56 - 1);
        const double C278 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C79 / 0.66, 2)) /
                            (0.66 * xc_math::sqrt(Pi));
        const double C279 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))) / xc_math::pow(C79, 2);
        const double C280 =
            ((C278 + C279) - -0.99 / xc_math::pow(C79, 2)) * 0.0042 * xc_math::pow(rhoA, C56);
        const double C281 = (C98 * C274 / xc_math::pow(C73, 2) - C277 / C73) +
                            C103 * 2.64 * C280 / (C73 * 6. * C78);
        const double C282 = (1 - xc_math::exp(-1. / (4. * xc_math::pow(C80, 2)))) * 0.0042 *
                            xc_math::pow(rhoA, C56);
        const double C283 = C281 + C106 * 2.64 * C282 / (C73 * 6. * C78);
        const double C284 =
            (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))) * -8. * C80;
        const double C285 = C104 * -2.64 * C284 * 0.0042 * xc_math::pow(rhoA, C56) /
                            (C73 * xc_math::pow(4. * xc_math::pow(C80, 2), 2) * 6. * C78);
        const double C286 = (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2)));
        const double C287 = (xc_math::sqrt(Pi) * xc_math::erf(C79 / 0.66) + C286) - 0.99 / C79;
        const double C288 = C102 * 0.1584e2 * (C287 + C82) * 0.0042 * xc_math::pow(rhoA, C56);
        const double C289 = ((C283 + C285) - C288 / (C73 * xc_math::pow(6. * C78, 2))) * C91;
        const double C290 = (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2)));
        const double C291 = (xc_math::sqrt(Pi) * xc_math::erf(C79 / 0.66) + C290) - 0.99 / C79;
        const double C292 =
            (1. - 2.64 * (C291 + C82) / (6. * C78)) * xc_math::pow(rhoA, C56) * 0.0042 * C65;
        const double C293 = (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2)));
        const double C294 = (xc_math::sqrt(Pi) * xc_math::erf(C79 / 0.66) + C293) - 0.99 / C79;
        const double C295 = (1. - 2.64 * (C294 + C82) / (6. * C78)) * C56 *
                            xc_math::pow(rhoA, C56 - 1) * 0.0042 * C65;
        const double C296 = (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2)));
        const double C297 = (xc_math::sqrt(Pi) * xc_math::erf(C79 / 0.66) + C296) - 0.99 / C79;
        const double C298 =
            (1. - 2.64 * (C297 + C82) / (6. * C78)) * 0.0042 * xc_math::pow(rhoA, C56);
        const double C299 = (-C295) / xc_math::pow(C73, 2) - C91 * C298 / xc_math::pow(C73, 2);
        const double C300 = (-C98 * C292 * 2 * C73) / xc_math::pow(C73, 4) - C299;
        const double C301 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C79 / 0.66, 2)) /
                            (0.66 * xc_math::sqrt(Pi));
        const double C302 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))) / xc_math::pow(C79, 2);
        const double C303 =
            ((C301 + C302) - -0.99 / xc_math::pow(C79, 2)) * xc_math::pow(rhoA, C56) * 0.0042 * C65;
        const double C304 = C103 * -2.64 * C303 / (xc_math::pow(C73, 2) * 6. * C78);
        const double C305 = (1 - xc_math::exp(-1. / (4. * xc_math::pow(C80, 2)))) *
                            xc_math::pow(rhoA, C56) * 0.0042 * C65;
        const double C306 = C106 * -2.64 * C305 / (xc_math::pow(C73, 2) * 6. * C78);
        const double C307 =
            (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))) * -8. * C80;
        const double C308 = C104 * 2.64 * C307 * xc_math::pow(rhoA, C56) * 0.0042 * C65;
        const double C309 =
            xc_math::pow(C73, 2) * xc_math::pow(4. * xc_math::pow(C80, 2), 2) * 6. * C78;
        const double C310 = (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2)));
        const double C311 = (xc_math::sqrt(Pi) * xc_math::erf(C79 / 0.66) + C310) - 0.99 / C79;
        const double C312 = -0.1584e2 * (C311 + C82) * xc_math::pow(rhoA, C56) * 0.0042 * C65;
        const double C313 = C102 * C312 / (xc_math::pow(C73, 2) * xc_math::pow(6. * C78, 2));
        const double C314 =
            (((C214 + C243) + C271) + C289) + ((((C300 + C304) + C306) + C308 / C309) - C313) * C98;
        const double C315 = (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2)));
        const double C316 = (xc_math::sqrt(Pi) * xc_math::erf(C79 / 0.66) + C315) - 0.99 / C79;
        const double C317 =
            (1. - 2.64 * (C316 + C82) / (6. * C78)) * 0.0042 * xc_math::pow(rhoA, C56);
        const double C318 = (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2)));
        const double C319 = (xc_math::sqrt(Pi) * xc_math::erf(C79 / 0.66) + C318) - 0.99 / C79;
        const double C320 = C317 / C73 + C102 * 0. * (C319 + C82) / xc_math::pow(6. * C78, 2);
        const double C321 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C79 / 0.66, 2)) /
                            (0.66 * xc_math::sqrt(Pi));
        const double C322 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))) / xc_math::pow(C79, 2);
        const double C323 = xc_math::pow(rhoA, C56) * (C64 / 2. + 0.0042 * C65 / C73) * 2.64 *
                            ((C321 + C322) - -0.99 / xc_math::pow(C79, 2));
        const double C324 = (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2)));
        const double C325 = (xc_math::sqrt(Pi) * xc_math::erf(C79 / 0.66) + C324) - 0.99 / C79;
        const double C326 =
            C323 / (6. * C78) - C102 * 0. * (C325 + C82) / xc_math::pow(6. * C78, 2);
        const double C327 = xc_math::pow(rhoA, C56) * (C64 / 2. + 0.0042 * C65 / C73) * 2.64 *
                            (1 - xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))));
        const double C328 = (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2)));
        const double C329 = (xc_math::sqrt(Pi) * xc_math::erf(C79 / 0.66) + C328) - 0.99 / C79;
        const double C330 =
            C327 / (6. * C78) - C102 * 0. * (C329 + C82) / xc_math::pow(6. * C78, 2);
        const double C331 =
            (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2))) * -8. * C80;
        const double C332 =
            xc_math::pow(rhoA, C56) * (C64 / 2. + 0.0042 * C65 / C73) * -2.64 * C331;
        const double C333 = (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2)));
        const double C334 = (xc_math::sqrt(Pi) * xc_math::erf(C79 / 0.66) + C333) - 0.99 / C79;
        const double C335 = C332 / (xc_math::pow(4. * xc_math::pow(C80, 2), 2) * 6. * C78) -
                            C102 * 0. * (C334 + C82) / xc_math::pow(6. * C78, 2);
        const double C336 = (((C314 - C320 * C128) + C326 * C140) + C330 * C143) + C335 * C141;
        const double C337 = (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2)));
        const double C338 = (xc_math::sqrt(Pi) * xc_math::erf(C79 / 0.66) + C337) - 0.99 / C79;
        const double C339 = (0.66 / C79 - C82) * xc_math::exp(-1. / (4. * xc_math::pow(C80, 2)));
        const double C340 = (xc_math::sqrt(Pi) * xc_math::erf(C79 / 0.66) + C339) - 0.99 / C79;
        const double C341 =
            xc_math::pow(rhoA, C56) * (C64 / 2. + 0.0042 * C65 / C73) * 0.1584e2 * (C340 + C82);
        const double C342 = C139 * (C102 * 0. * (C338 + C82) + C341) / xc_math::pow(6. * C78, 2);
        upper[0] = C336 - C342;

        const double C343 = 4. * Pi;
        const double C344 = 9. * Pi;
        const double C345 = rhoA + 1e-16;
        const double C346 = 1. / 3.;
        const double C347 = 4. / 3.;
        const double C348 = 8. / 3.;
        const double C349 = 12. / 3.;
        const double C350 = xc_math::sqrt(sigmaAa);
        const double C351 = 2 * C350;
        const double C352 = 3. / C343;
        const double C353 = xc_math::pow(C345, C346);
        const double C354 = xc_math::pow(C345, C347);
        const double C355 = xc_math::pow(C345, C348);
        const double C356 = xc_math::pow(C345, C349);
        const double C357 = xc_math::pow(rhoA, C347);
        const double C358 = 2. * C355;
        const double C359 = 3. * C355;
        const double C360 = 4. * C353;
        const double C361 = C353 * sigmaAa;
        const double C362 = C350 / C354;
        const double C363 = xc_math::pow(C352, C346);
        const double C364 = -8. * C361;
        const double C365 = 3. * C363;
        const double C366 = C350 * C360;
        const double C367 = C354 * C359;
        const double C368 = excgrid::internal::AsinhOverX(C362);
        const double C369 = excgrid::internal::AsinhOverXDerivX2(C362);
        const double C370 = xc_math::pow(C362, 2);
        const double C371 = 0.0084 * C370;
        const double C372 = C368 * C364;
        const double C373 = C369 * C351;
        const double C374 = C370 * C368;
        const double C375 = C370 + 1.;
        const double C376 = 0.0252 * C374;
        const double C377 = C373 * C366;
        const double C378 = C372 / C367;
        const double C379 = xc_math::sqrt(C375);
        const double C380 = C376 + 1.;
        const double C381 = 1. / C379;
        const double C382 = C377 / 3.;
        const double C383 = 2. * C380;
        const double C384 = C368 + C381;
        const double C385 = -C382;
        const double C386 = C371 / C380;
        const double C387 = xc_math::pow(C380, 2);
        const double C388 = C370 * C384;
        const double C389 = C387 * C358;
        const double C390 = C365 + C386;
        const double C391 = C385 / C356;
        const double C392 = 0.0252 * C388;
        const double C393 = C370 * C391;
        const double C394 = C344 / C390;
        const double C395 = C393 + C378;
        const double C396 = C383 - C392;
        const double C397 = xc_math::sqrt(C394);
        const double C398 = C357 * C396;
        const double C399 = C397 * C353;
        const double C400 = 0.0042 * C398;
        const double C401 = 2. * C399;
        const double C402 = 0.33 / C401;
        const double C403 = excgrid::internal::SrB88B0(C402);
        upper[2] =
            -(C389 * (C403 * 0.0042 *
                          (C357 * (0.0504 * C395 -
                                   0.0252 * (C370 * (C391 - C364 / (C367 * 2 * C379 * C375)) +
                                             C384 * C364 / C367)) +
                           C396 * 4. * xc_math::pow(rhoA, C346) / 3.) +
                      (-excgrid::internal::SrB88B1(C402) * 0.66 *
                       (C397 * xc_math::pow(C345, -2. / 3.) / 3. -
                        C353 * 9. * Pi *
                            (C380 * -0.0672 * C361 / C367 - 0.0084 * C370 * 0.0252 * C395) /
                            (C387 * xc_math::pow(C390, 2) * 2 * C397))) /
                          xc_math::pow(C401, 2) * C400) -
              C403 * C400 *
                  (C387 * 16. * xc_math::pow(C345, 5. / 3.) / 3. + 0.0504 * C395 * C380 * C358)) /
            xc_math::pow(C389, 2);

        const double C404 = 4. * Pi;
        const double C405 = 9. * Pi;
        const double C406 = rhoA + 1e-16;
        const double C407 = 1. / 3.;
        const double C408 = 4. / 3.;
        const double C409 = 8. / 3.;
        const double C410 = xc_math::sqrt(sigmaAa);
        const double C411 = 3. / C404;
        const double C412 = xc_math::pow(C406, C407);
        const double C413 = xc_math::pow(C406, C408);
        const double C414 = xc_math::pow(C406, C409);
        const double C415 = xc_math::pow(rhoA, C408);
        const double C416 = 2. * C414;
        const double C417 = C410 / C413;
        const double C418 = xc_math::pow(C411, C407);
        const double C419 = 3. * C418;
        const double C420 = excgrid::internal::AsinhOverX(C417);
        const double C421 = excgrid::internal::AsinhOverXDerivX2(C417);
        const double C422 = xc_math::pow(C417, 2);
        const double C423 = 0.0084 * C422;
        const double C424 = C422 * C420;
        const double C425 = C422 + 1.;
        const double C426 = C420 / C414;
        const double C427 = C421 / C414;
        const double C428 = 0.0252 * C424;
        const double C429 = C422 * C427;
        const double C430 = xc_math::sqrt(C425);
        const double C431 = C428 + 1.;
        const double C432 = C429 + C426;
        const double C433 = 1. / C430;
        const double C434 = 2. * C431;
        const double C435 = C420 + C433;
        const double C436 = C423 / C431;
        const double C437 = xc_math::pow(C431, 2);
        const double C438 = C422 * C435;
        const double C439 = C437 * C416;
        const double C440 = C419 + C436;
        const double C441 = 0.0252 * C438;
        const double C442 = C405 / C440;
        const double C443 = C434 - C441;
        const double C444 = xc_math::sqrt(C442);
        const double C445 = C415 * C443;
        const double C446 = C444 * C412;
        const double C447 = 0.0042 * C445;
        const double C448 = 2. * C446;
        const double C449 = 0.33 / C448;
        const double C450 = excgrid::internal::SrB88B0(C449);
        upper[9] =
            -(C439 * (C450 * 0.0042 * C415 *
                          (0.0504 * C432 -
                           0.0252 * (C422 * (C427 - 1 / (C425 * C430 * 2 * C414)) + C435 / C414)) +
                      (-excgrid::internal::SrB88B1(C449) * -0.66 * C412 * 9. * Pi *
                       (0.0084 * C431 / C414 - 0.0084 * C422 * 0.0252 * C432) /
                       (C437 * xc_math::pow(C440, 2) * 2 * C444)) /
                          xc_math::pow(C448, 2) * C447) -
              C450 * C447 * 0.0504 * C432 * C431 * C416) /
            xc_math::pow(C439, 2);

    } else
    {
        const double C860 = 4. * Pi;
        const double C861 = 9. * Pi;
        const double C862 = rhoA + 1e-16;
        const double C863 = 1. / 3.;
        const double C864 = 4. / 3.;
        const double C865 = xc_math::sqrt(sigmaAa);
        const double C866 = 0.0252 * C865;
        const double C867 = 3. / C860;
        const double C868 = xc_math::pow(C862, C863);
        const double C869 = xc_math::pow(C862, C864);
        const double C870 = C865 / C869;
        const double C871 = xc_math::pow(C867, C863);
        const double C872 = 3. * C871;
        const double C873 = xc_math::pow(C870, 2);
        const double C874 = 0.0084 * C873;
        const double C875 = C873 + 1.;
        const double C876 = xc_math::sqrt(C875);
        const double C877 = C870 + C876;
        const double C878 = xc_math::log(C877);
        const double C879 = C878 * C866;
        const double C880 = C879 / C869;
        const double C881 = C880 + 1.;
        const double C882 = C874 / C881;
        const double C883 = C872 + C882;
        const double C884 = C861 / C883;
        const double C885 = xc_math::sqrt(C884);
        const double C886 = C885 * C868;
        const double C887 = 2. * C886;
        const double C888 = C887 / 0.66;
        const double C890 = 1;
        const double C891 = C863 * xc_math::pow(C862, C863 - 1) * C890;
        const double C892 = C864 * xc_math::pow(C862, C864 - 1) * C890;
        const double C893 = (-C892 * xc_math::sqrt(sigmaAa + SigmaGuard)) / xc_math::pow(C869, 2);
        const double C894 = 2 * C870 * C893;
        const double C895 = 0.0084 * C894;
        const double C896 = C894;
        const double C897 = C893 + C896 / (2 * xc_math::sqrt(C875));
        const double C898 = C897 / C877;
        const double C899 = C866 * C898;
        const double C900 = C899 / C869 - C892 * C879 / xc_math::pow(C869, 2);
        const double C901 = C900;
        const double C902 = C895 / C881 - C901 * C874 / xc_math::pow(C881, 2);
        const double C903 = C902;
        const double C904 = (-C903 * C861) / xc_math::pow(C883, 2);
        const double C905 = C904 * C868 / (2 * xc_math::sqrt(C884)) + xc_math::sqrt(C884) * C891;
        const double C906 = 2. * C905;
        const double C907 = C906 / 0.66;
        const double C924 =
            C863 * (C863 - 1) * xc_math::pow(C862, C863 - 2) * xc_math::pow(C890, 2);
        const double C925 =
            C864 * (C864 - 1) * xc_math::pow(C862, C864 - 2) * xc_math::pow(C890, 2);
        const double C926 =
            C892 * C892 * xc_math::sqrt(sigmaAa + SigmaGuard) * 2 * C869 / xc_math::pow(C869, 4) -
            C925 * xc_math::sqrt(sigmaAa + SigmaGuard) / xc_math::pow(C869, 2);
        const double C927 = 2 * xc_math::pow(C893, 2) + 2 * C870 * C926;
        const double C928 = 0.0084 * C927;
        const double C929 = C927;
        const double C930 = (C926 + C929 / (2 * xc_math::sqrt(C875))) -
                            xc_math::pow(C896, 2) /
                                (xc_math::sqrt(C875) * xc_math::pow(2 * xc_math::sqrt(C875), 2));
        const double C931 = C930 / C877 - xc_math::pow(C897, 2) / xc_math::pow(C877, 2);
        const double C932 = C866 * C931;
        const double C933 = ((C932 / C869 + ((-C899) / xc_math::pow(C869, 2) -
                                             (-C892 * C879 * 2 * C869) / xc_math::pow(C869, 4)) *
                                                C892) -
                             C925 * C879 / xc_math::pow(C869, 2)) -
                            C899 * C892 / xc_math::pow(C869, 2);
        const double C934 = C933;
        const double C935 = ((C928 / C881 + ((-C895) / xc_math::pow(C881, 2) -
                                             (-C901 * C874 * 2 * C881) / xc_math::pow(C881, 4)) *
                                                C901) -
                             C934 * C874 / xc_math::pow(C881, 2)) -
                            C895 * C901 / xc_math::pow(C881, 2);
        const double C936 = C935;
        const double C937 = C903 * C903 * C861 * 2 * C883 / xc_math::pow(C883, 4) -
                            C936 * C861 / xc_math::pow(C883, 2);
        const double C938 =
            ((C937 * C868 + C891 * C904) / (2 * xc_math::sqrt(C884)) +
             (C891 / (2 * xc_math::sqrt(C884)) -
              C904 * C868 / (xc_math::sqrt(C884) * xc_math::pow(2 * xc_math::sqrt(C884), 2))) *
                 C904) +
            xc_math::sqrt(C884) * C924;
        const double C939 = 2. * C938;
        const double C940 = C939 / 0.66;
        const double C941 = (xc_math::pow(C888, 2) / 9. - xc_math::pow(C888, 4) / 60.) +
                            xc_math::pow(C888, 6) / 420.;
        const double C942 =
            (C941 - xc_math::pow(C888, 8) / 3240.) + xc_math::pow(C888, 10) / 27720.;
        const double C943 =
            (C942 - xc_math::pow(C888, 12) / 262080.) + xc_math::pow(C888, 14) / 2721600.;
        const double C944 =
            (C943 - xc_math::pow(C888, 16) / 30844800.) + xc_math::pow(C888, 18) / 379209600.;
        const double C945 =
            (C944 - xc_math::pow(C888, 20) / 5029516800.) + xc_math::pow(C888, 22) / 71610739200.;
        const double C946 = (C945 - xc_math::pow(C888, 24) / 1089728640000.) * C864 *
                            xc_math::pow(rhoA, C864 - 1) * 0.0042 * C873;
        const double C947 = (xc_math::pow(C888, 2) / 9. - xc_math::pow(C888, 4) / 60.) +
                            xc_math::pow(C888, 6) / 420.;
        const double C948 =
            (C947 - xc_math::pow(C888, 8) / 3240.) + xc_math::pow(C888, 10) / 27720.;
        const double C949 =
            (C948 - xc_math::pow(C888, 12) / 262080.) + xc_math::pow(C888, 14) / 2721600.;
        const double C950 =
            (C949 - xc_math::pow(C888, 16) / 30844800.) + xc_math::pow(C888, 18) / 379209600.;
        const double C951 =
            (C950 - xc_math::pow(C888, 20) / 5029516800.) + xc_math::pow(C888, 22) / 71610739200.;
        const double C952 = (C951 - xc_math::pow(C888, 24) / 1089728640000.) * 0.0042 * C864 *
                            xc_math::pow(rhoA, C864 - 1);
        const double C953 =
            C864 * (C864 - 1) * xc_math::pow(rhoA, C864 - 2) * (C872 / 2. + 0.0042 * C873 / C881);
        const double C954 = (xc_math::pow(C888, 2) / 9. - xc_math::pow(C888, 4) / 60.) +
                            xc_math::pow(C888, 6) / 420.;
        const double C955 =
            (C954 - xc_math::pow(C888, 8) / 3240.) + xc_math::pow(C888, 10) / 27720.;
        const double C956 =
            (C955 - xc_math::pow(C888, 12) / 262080.) + xc_math::pow(C888, 14) / 2721600.;
        const double C957 =
            (C956 - xc_math::pow(C888, 16) / 30844800.) + xc_math::pow(C888, 18) / 379209600.;
        const double C958 =
            (C957 - xc_math::pow(C888, 20) / 5029516800.) + xc_math::pow(C888, 22) / 71610739200.;
        const double C959 =
            C894 * C952 / C881 + C953 * (C958 - xc_math::pow(C888, 24) / 1089728640000.);
        const double C960 =
            C864 * xc_math::pow(rhoA, C864 - 1) * (C872 / 2. + 0.0042 * C873 / C881);
        const double C961 =
            (2 * C888 / 9. - 4 * xc_math::pow(C888, 3) / 60.) + 6 * xc_math::pow(C888, 5) / 420.;
        const double C962 =
            (C961 - 8 * xc_math::pow(C888, 7) / 3240.) + 10 * xc_math::pow(C888, 9) / 27720.;
        const double C963 =
            (C962 - 12 * xc_math::pow(C888, 11) / 262080.) + 14 * xc_math::pow(C888, 13) / 2721600.;
        const double C964 = (C963 - 16 * xc_math::pow(C888, 15) / 30844800.) +
                            18 * xc_math::pow(C888, 17) / 379209600.;
        const double C965 = (C964 - 20 * xc_math::pow(C888, 19) / 5029516800.) +
                            22 * xc_math::pow(C888, 21) / 71610739200.;
        const double C966 = C960 * (C965 - 24 * xc_math::pow(C888, 23) / 1089728640000.);
        const double C967 = (C901 * C946 / xc_math::pow(C881, 2) - C959) - C966 * C907;
        const double C968 = (xc_math::pow(C888, 2) / 9. - xc_math::pow(C888, 4) / 60.) +
                            xc_math::pow(C888, 6) / 420.;
        const double C969 =
            (C968 - xc_math::pow(C888, 8) / 3240.) + xc_math::pow(C888, 10) / 27720.;
        const double C970 =
            (C969 - xc_math::pow(C888, 12) / 262080.) + xc_math::pow(C888, 14) / 2721600.;
        const double C971 =
            (C970 - xc_math::pow(C888, 16) / 30844800.) + xc_math::pow(C888, 18) / 379209600.;
        const double C972 =
            (C971 - xc_math::pow(C888, 20) / 5029516800.) + xc_math::pow(C888, 22) / 71610739200.;
        const double C973 = (C972 - xc_math::pow(C888, 24) / 1089728640000.) *
                            xc_math::pow(rhoA, C864) * 0.0042 * C873;
        const double C974 =
            (2 * C888 / 9. - 4 * xc_math::pow(C888, 3) / 60.) + 6 * xc_math::pow(C888, 5) / 420.;
        const double C975 =
            (C974 - 8 * xc_math::pow(C888, 7) / 3240.) + 10 * xc_math::pow(C888, 9) / 27720.;
        const double C976 =
            (C975 - 12 * xc_math::pow(C888, 11) / 262080.) + 14 * xc_math::pow(C888, 13) / 2721600.;
        const double C977 = (C976 - 16 * xc_math::pow(C888, 15) / 30844800.) +
                            18 * xc_math::pow(C888, 17) / 379209600.;
        const double C978 = (C977 - 20 * xc_math::pow(C888, 19) / 5029516800.) +
                            22 * xc_math::pow(C888, 21) / 71610739200.;
        const double C979 = (C978 - 24 * xc_math::pow(C888, 23) / 1089728640000.) *
                            xc_math::pow(rhoA, C864) * 0.0042 * C873;
        const double C980 =
            (2 * C888 / 9. - 4 * xc_math::pow(C888, 3) / 60.) + 6 * xc_math::pow(C888, 5) / 420.;
        const double C981 =
            (C980 - 8 * xc_math::pow(C888, 7) / 3240.) + 10 * xc_math::pow(C888, 9) / 27720.;
        const double C982 =
            (C981 - 12 * xc_math::pow(C888, 11) / 262080.) + 14 * xc_math::pow(C888, 13) / 2721600.;
        const double C983 = (C982 - 16 * xc_math::pow(C888, 15) / 30844800.) +
                            18 * xc_math::pow(C888, 17) / 379209600.;
        const double C984 = (C983 - 20 * xc_math::pow(C888, 19) / 5029516800.) +
                            22 * xc_math::pow(C888, 21) / 71610739200.;
        const double C985 = (C984 - 24 * xc_math::pow(C888, 23) / 1089728640000.) * 0.0042 *
                            xc_math::pow(rhoA, C864);
        const double C986 =
            C864 * xc_math::pow(rhoA, C864 - 1) * (C872 / 2. + 0.0042 * C873 / C881);
        const double C987 =
            (2 * C888 / 9. - 4 * xc_math::pow(C888, 3) / 60.) + 6 * xc_math::pow(C888, 5) / 420.;
        const double C988 =
            (C987 - 8 * xc_math::pow(C888, 7) / 3240.) + 10 * xc_math::pow(C888, 9) / 27720.;
        const double C989 =
            (C988 - 12 * xc_math::pow(C888, 11) / 262080.) + 14 * xc_math::pow(C888, 13) / 2721600.;
        const double C990 = (C989 - 16 * xc_math::pow(C888, 15) / 30844800.) +
                            18 * xc_math::pow(C888, 17) / 379209600.;
        const double C991 = (C990 - 20 * xc_math::pow(C888, 19) / 5029516800.) +
                            22 * xc_math::pow(C888, 21) / 71610739200.;
        const double C992 = C986 * (C991 - 24 * xc_math::pow(C888, 23) / 1089728640000.);
        const double C993 = C901 * C979 / xc_math::pow(C881, 2) - (C894 * C985 / C881 + C992);
        const double C994 = xc_math::pow(rhoA, C864) * (C872 / 2. + 0.0042 * C873 / C881);
        const double C995 =
            (2 / 9. - 12 * xc_math::pow(C888, 2) / 60.) + 30 * xc_math::pow(C888, 4) / 420.;
        const double C996 =
            (C995 - 56 * xc_math::pow(C888, 6) / 3240.) + 90 * xc_math::pow(C888, 8) / 27720.;
        const double C997 = (C996 - 132 * xc_math::pow(C888, 10) / 262080.) +
                            182 * xc_math::pow(C888, 12) / 2721600.;
        const double C998 = (C997 - 240 * xc_math::pow(C888, 14) / 30844800.) +
                            306 * xc_math::pow(C888, 16) / 379209600.;
        const double C999 = (C998 - 380 * xc_math::pow(C888, 18) / 5029516800.) +
                            462 * xc_math::pow(C888, 20) / 71610739200.;
        const double C1000 = C994 * (C999 - 552 * xc_math::pow(C888, 22) / 1089728640000.);
        const double C1001 =
            (C967 + C934 * C973 / xc_math::pow(C881, 2)) + (C993 - C1000 * C907) * C907;
        const double C1002 = (xc_math::pow(C888, 2) / 9. - xc_math::pow(C888, 4) / 60.) +
                             xc_math::pow(C888, 6) / 420.;
        const double C1003 =
            (C1002 - xc_math::pow(C888, 8) / 3240.) + xc_math::pow(C888, 10) / 27720.;
        const double C1004 =
            (C1003 - xc_math::pow(C888, 12) / 262080.) + xc_math::pow(C888, 14) / 2721600.;
        const double C1005 =
            (C1004 - xc_math::pow(C888, 16) / 30844800.) + xc_math::pow(C888, 18) / 379209600.;
        const double C1006 =
            (C1005 - xc_math::pow(C888, 20) / 5029516800.) + xc_math::pow(C888, 22) / 71610739200.;
        const double C1007 =
            (C1006 - xc_math::pow(C888, 24) / 1089728640000.) * 0.0042 * xc_math::pow(rhoA, C864);
        const double C1008 = (xc_math::pow(C888, 2) / 9. - xc_math::pow(C888, 4) / 60.) +
                             xc_math::pow(C888, 6) / 420.;
        const double C1009 =
            (C1008 - xc_math::pow(C888, 8) / 3240.) + xc_math::pow(C888, 10) / 27720.;
        const double C1010 =
            (C1009 - xc_math::pow(C888, 12) / 262080.) + xc_math::pow(C888, 14) / 2721600.;
        const double C1011 =
            (C1010 - xc_math::pow(C888, 16) / 30844800.) + xc_math::pow(C888, 18) / 379209600.;
        const double C1012 =
            (C1011 - xc_math::pow(C888, 20) / 5029516800.) + xc_math::pow(C888, 22) / 71610739200.;
        const double C1013 = (C1012 - xc_math::pow(C888, 24) / 1089728640000.) * 0.0042 * C864 *
                             xc_math::pow(rhoA, C864 - 1);
        const double C1014 =
            (2 * C888 / 9. - 4 * xc_math::pow(C888, 3) / 60.) + 6 * xc_math::pow(C888, 5) / 420.;
        const double C1015 =
            (C1014 - 8 * xc_math::pow(C888, 7) / 3240.) + 10 * xc_math::pow(C888, 9) / 27720.;
        const double C1016 = (C1015 - 12 * xc_math::pow(C888, 11) / 262080.) +
                             14 * xc_math::pow(C888, 13) / 2721600.;
        const double C1017 = (C1016 - 16 * xc_math::pow(C888, 15) / 30844800.) +
                             18 * xc_math::pow(C888, 17) / 379209600.;
        const double C1018 = (C1017 - 20 * xc_math::pow(C888, 19) / 5029516800.) +
                             22 * xc_math::pow(C888, 21) / 71610739200.;
        const double C1019 = (C1018 - 24 * xc_math::pow(C888, 23) / 1089728640000.) * 0.0042 *
                             xc_math::pow(rhoA, C864);
        const double C1020 =
            (C901 * C1007 / xc_math::pow(C881, 2) - C1013 / C881) - C907 * C1019 / C881;
        const double C1021 = (xc_math::pow(C888, 2) / 9. - xc_math::pow(C888, 4) / 60.) +
                             xc_math::pow(C888, 6) / 420.;
        const double C1022 =
            (C1021 - xc_math::pow(C888, 8) / 3240.) + xc_math::pow(C888, 10) / 27720.;
        const double C1023 =
            (C1022 - xc_math::pow(C888, 12) / 262080.) + xc_math::pow(C888, 14) / 2721600.;
        const double C1024 =
            (C1023 - xc_math::pow(C888, 16) / 30844800.) + xc_math::pow(C888, 18) / 379209600.;
        const double C1025 =
            (C1024 - xc_math::pow(C888, 20) / 5029516800.) + xc_math::pow(C888, 22) / 71610739200.;
        const double C1026 = (C1025 - xc_math::pow(C888, 24) / 1089728640000.) *
                             xc_math::pow(rhoA, C864) * 0.0042 * C873;
        const double C1027 = (xc_math::pow(C888, 2) / 9. - xc_math::pow(C888, 4) / 60.) +
                             xc_math::pow(C888, 6) / 420.;
        const double C1028 =
            (C1027 - xc_math::pow(C888, 8) / 3240.) + xc_math::pow(C888, 10) / 27720.;
        const double C1029 =
            (C1028 - xc_math::pow(C888, 12) / 262080.) + xc_math::pow(C888, 14) / 2721600.;
        const double C1030 =
            (C1029 - xc_math::pow(C888, 16) / 30844800.) + xc_math::pow(C888, 18) / 379209600.;
        const double C1031 =
            (C1030 - xc_math::pow(C888, 20) / 5029516800.) + xc_math::pow(C888, 22) / 71610739200.;
        const double C1032 = (C1031 - xc_math::pow(C888, 24) / 1089728640000.) * C864 *
                             xc_math::pow(rhoA, C864 - 1) * 0.0042 * C873;
        const double C1033 = (xc_math::pow(C888, 2) / 9. - xc_math::pow(C888, 4) / 60.) +
                             xc_math::pow(C888, 6) / 420.;
        const double C1034 =
            (C1033 - xc_math::pow(C888, 8) / 3240.) + xc_math::pow(C888, 10) / 27720.;
        const double C1035 =
            (C1034 - xc_math::pow(C888, 12) / 262080.) + xc_math::pow(C888, 14) / 2721600.;
        const double C1036 =
            (C1035 - xc_math::pow(C888, 16) / 30844800.) + xc_math::pow(C888, 18) / 379209600.;
        const double C1037 =
            (C1036 - xc_math::pow(C888, 20) / 5029516800.) + xc_math::pow(C888, 22) / 71610739200.;
        const double C1038 =
            (C1037 - xc_math::pow(C888, 24) / 1089728640000.) * 0.0042 * xc_math::pow(rhoA, C864);
        const double C1039 =
            (-C1032) / xc_math::pow(C881, 2) - C894 * C1038 / xc_math::pow(C881, 2);
        const double C1040 = (-C901 * C1026 * 2 * C881) / xc_math::pow(C881, 4) - C1039;
        const double C1041 =
            (2 * C888 / 9. - 4 * xc_math::pow(C888, 3) / 60.) + 6 * xc_math::pow(C888, 5) / 420.;
        const double C1042 =
            (C1041 - 8 * xc_math::pow(C888, 7) / 3240.) + 10 * xc_math::pow(C888, 9) / 27720.;
        const double C1043 = (C1042 - 12 * xc_math::pow(C888, 11) / 262080.) +
                             14 * xc_math::pow(C888, 13) / 2721600.;
        const double C1044 = (C1043 - 16 * xc_math::pow(C888, 15) / 30844800.) +
                             18 * xc_math::pow(C888, 17) / 379209600.;
        const double C1045 = (C1044 - 20 * xc_math::pow(C888, 19) / 5029516800.) +
                             22 * xc_math::pow(C888, 21) / 71610739200.;
        const double C1046 = (C1045 - 24 * xc_math::pow(C888, 23) / 1089728640000.) *
                             xc_math::pow(rhoA, C864) * 0.0042 * C873;
        const double C1047 = (C1040 - (-C907 * C1046) / xc_math::pow(C881, 2)) * C901;
        const double C1048 = (xc_math::pow(C888, 2) / 9. - xc_math::pow(C888, 4) / 60.) +
                             xc_math::pow(C888, 6) / 420.;
        const double C1049 =
            (C1048 - xc_math::pow(C888, 8) / 3240.) + xc_math::pow(C888, 10) / 27720.;
        const double C1050 =
            (C1049 - xc_math::pow(C888, 12) / 262080.) + xc_math::pow(C888, 14) / 2721600.;
        const double C1051 =
            (C1050 - xc_math::pow(C888, 16) / 30844800.) + xc_math::pow(C888, 18) / 379209600.;
        const double C1052 =
            (C1051 - xc_math::pow(C888, 20) / 5029516800.) + xc_math::pow(C888, 22) / 71610739200.;
        const double C1053 =
            (C1052 - xc_math::pow(C888, 24) / 1089728640000.) * 0.0042 * xc_math::pow(rhoA, C864);
        const double C1054 = xc_math::pow(rhoA, C864) * (C872 / 2. + 0.0042 * C873 / C881);
        const double C1055 =
            (2 * C888 / 9. - 4 * xc_math::pow(C888, 3) / 60.) + 6 * xc_math::pow(C888, 5) / 420.;
        const double C1056 =
            (C1055 - 8 * xc_math::pow(C888, 7) / 3240.) + 10 * xc_math::pow(C888, 9) / 27720.;
        const double C1057 = (C1056 - 12 * xc_math::pow(C888, 11) / 262080.) +
                             14 * xc_math::pow(C888, 13) / 2721600.;
        const double C1058 = (C1057 - 16 * xc_math::pow(C888, 15) / 30844800.) +
                             18 * xc_math::pow(C888, 17) / 379209600.;
        const double C1059 = (C1058 - 20 * xc_math::pow(C888, 19) / 5029516800.) +
                             22 * xc_math::pow(C888, 21) / 71610739200.;
        const double C1060 = C1054 * (C1059 - 24 * xc_math::pow(C888, 23) / 1089728640000.);
        const double C1061 =
            (((C1001 + C1020 * C894) + C1047) - C927 * C1053 / C881) - C1060 * C940;
        upper[0] = C1061;

        const double C1062 = 4. * Pi;
        const double C1063 = 9. * Pi;
        const double C1064 = rhoA + 1e-16;
        const double C1065 = 1. / 3.;
        const double C1066 = 4. / 3.;
        const double C1067 = 8. / 3.;
        const double C1068 = 12. / 3.;
        const double C1069 = xc_math::sqrt(sigmaAa);
        const double C1070 = 2 * C1069;
        const double C1071 = 3. / C1062;
        const double C1072 = xc_math::pow(C1064, C1065);
        const double C1073 = xc_math::pow(C1064, C1066);
        const double C1074 = xc_math::pow(C1064, C1067);
        const double C1075 = xc_math::pow(C1064, C1068);
        const double C1076 = xc_math::pow(rhoA, C1066);
        const double C1077 = 2. * C1074;
        const double C1078 = 3. * C1074;
        const double C1079 = 4. * C1072;
        const double C1080 = C1072 * sigmaAa;
        const double C1081 = C1069 / C1073;
        const double C1082 = xc_math::pow(C1071, C1065);
        const double C1083 = -8. * C1080;
        const double C1084 = 3. * C1082;
        const double C1085 = C1069 * C1079;
        const double C1086 = C1073 * C1078;
        const double C1087 = excgrid::internal::AsinhOverX(C1081);
        const double C1088 = excgrid::internal::AsinhOverXDerivX2(C1081);
        const double C1089 = xc_math::pow(C1081, 2);
        const double C1090 = 0.0084 * C1089;
        const double C1091 = C1087 * C1083;
        const double C1092 = C1088 * C1070;
        const double C1093 = C1089 * C1087;
        const double C1094 = C1089 + 1.;
        const double C1095 = 0.0252 * C1093;
        const double C1096 = C1092 * C1085;
        const double C1097 = C1091 / C1086;
        const double C1098 = xc_math::sqrt(C1094);
        const double C1099 = C1095 + 1.;
        const double C1100 = 1. / C1098;
        const double C1101 = C1096 / 3.;
        const double C1102 = 2. * C1099;
        const double C1103 = C1087 + C1100;
        const double C1104 = -C1101;
        const double C1105 = C1090 / C1099;
        const double C1106 = xc_math::pow(C1099, 2);
        const double C1107 = C1089 * C1103;
        const double C1108 = C1106 * C1077;
        const double C1109 = C1084 + C1105;
        const double C1110 = C1104 / C1075;
        const double C1111 = 0.0252 * C1107;
        const double C1112 = C1089 * C1110;
        const double C1113 = C1063 / C1109;
        const double C1114 = C1112 + C1097;
        const double C1115 = C1102 - C1111;
        const double C1116 = xc_math::sqrt(C1113);
        const double C1117 = C1076 * C1115;
        const double C1118 = C1116 * C1072;
        const double C1119 = 0.0042 * C1117;
        const double C1120 = 2. * C1118;
        const double C1121 = 0.33 / C1120;
        const double C1122 = excgrid::internal::SrB88B0(C1121);
        upper[2] =
            -(C1108 *
                  (C1122 * 0.0042 *
                       (C1076 * (0.0504 * C1114 -
                                 0.0252 * (C1089 * (C1110 - C1083 / (C1086 * 2 * C1098 * C1094)) +
                                           C1103 * C1083 / C1086)) +
                        C1115 * 4. * xc_math::pow(rhoA, C1065) / 3.) +
                   (-excgrid::internal::SrB88B1(C1121) * 0.66 *
                    (C1116 * xc_math::pow(C1064, -2. / 3.) / 3. -
                     C1072 * 9. * Pi *
                         (C1099 * -0.0672 * C1080 / C1086 - 0.0084 * C1089 * 0.0252 * C1114) /
                         (C1106 * xc_math::pow(C1109, 2) * 2 * C1116))) /
                       xc_math::pow(C1120, 2) * C1119) -
              C1122 * C1119 *
                  (C1106 * 16. * xc_math::pow(C1064, 5. / 3.) / 3. +
                   0.0504 * C1114 * C1099 * C1077)) /
            xc_math::pow(C1108, 2);

        const double C1123 = 4. * Pi;
        const double C1124 = 9. * Pi;
        const double C1125 = rhoA + 1e-16;
        const double C1126 = 1. / 3.;
        const double C1127 = 4. / 3.;
        const double C1128 = 8. / 3.;
        const double C1129 = xc_math::sqrt(sigmaAa);
        const double C1130 = 3. / C1123;
        const double C1131 = xc_math::pow(C1125, C1126);
        const double C1132 = xc_math::pow(C1125, C1127);
        const double C1133 = xc_math::pow(C1125, C1128);
        const double C1134 = xc_math::pow(rhoA, C1127);
        const double C1135 = 2. * C1133;
        const double C1136 = C1129 / C1132;
        const double C1137 = xc_math::pow(C1130, C1126);
        const double C1138 = 3. * C1137;
        const double C1139 = excgrid::internal::AsinhOverX(C1136);
        const double C1140 = excgrid::internal::AsinhOverXDerivX2(C1136);
        const double C1141 = xc_math::pow(C1136, 2);
        const double C1142 = 0.0084 * C1141;
        const double C1143 = C1141 * C1139;
        const double C1144 = C1141 + 1.;
        const double C1145 = C1139 / C1133;
        const double C1146 = C1140 / C1133;
        const double C1147 = 0.0252 * C1143;
        const double C1148 = C1141 * C1146;
        const double C1149 = xc_math::sqrt(C1144);
        const double C1150 = C1147 + 1.;
        const double C1151 = C1148 + C1145;
        const double C1152 = 1. / C1149;
        const double C1153 = 2. * C1150;
        const double C1154 = C1139 + C1152;
        const double C1155 = C1142 / C1150;
        const double C1156 = xc_math::pow(C1150, 2);
        const double C1157 = C1141 * C1154;
        const double C1158 = C1156 * C1135;
        const double C1159 = C1138 + C1155;
        const double C1160 = 0.0252 * C1157;
        const double C1161 = C1124 / C1159;
        const double C1162 = C1153 - C1160;
        const double C1163 = xc_math::sqrt(C1161);
        const double C1164 = C1134 * C1162;
        const double C1165 = C1163 * C1131;
        const double C1166 = 0.0042 * C1164;
        const double C1167 = 2. * C1165;
        const double C1168 = 0.33 / C1167;
        const double C1169 = excgrid::internal::SrB88B0(C1168);
        upper[9] = -(C1158 * (C1169 * 0.0042 * C1134 *
                                  (0.0504 * C1151 -
                                   0.0252 * (C1141 * (C1146 - 1 / (C1144 * C1149 * 2 * C1133)) +
                                             C1154 / C1133)) +
                              (-excgrid::internal::SrB88B1(C1168) * -0.66 * C1131 * 9. * Pi *
                               (0.0084 * C1150 / C1133 - 0.0084 * C1141 * 0.0252 * C1151) /
                               (C1156 * xc_math::pow(C1159, 2) * 2 * C1163)) /
                                  xc_math::pow(C1167, 2) * C1166) -
                     C1169 * C1166 * 0.0504 * C1151 * C1150 * C1135) /
                   xc_math::pow(C1158, 2);
    }
    if (0.33 /
            (2. *
             xc_math::sqrt(
                 9. * Pi /
                 (3. * xc_math::pow(3. / (4. * Pi), 1. / 3.) +
                  0.0084 *
                      xc_math::pow(xc_math::sqrt(sigmaBb) / xc_math::pow(rhoB + 1e-16, 4. / 3.),
                                   2) /
                      (xc_math::log(
                           xc_math::sqrt(sigmaBb) / xc_math::pow(rhoB + 1e-16, 4. / 3.) +
                           xc_math::sqrt(xc_math::pow(xc_math::sqrt(sigmaBb) /
                                                          xc_math::pow(rhoB + 1e-16, 4. / 3.),
                                                      2) +
                                         1.)) *
                           0.0252 * xc_math::sqrt(sigmaBb) / xc_math::pow(rhoB + 1e-16, 4. / 3.) +
                       1.))) *
             xc_math::pow(rhoB + 1e-16, 1. / 3.)) <
        1.)
    {
        const double C451 = 4. * Pi;
        const double C452 = 9. * Pi;
        const double C453 = rhoB + 1e-16;
        const double C454 = 1. / 3.;
        const double C455 = 4. / 3.;
        const double C456 = xc_math::sqrt(sigmaBb);
        const double C457 = 0.0252 * C456;
        const double C458 = 3. / C451;
        const double C459 = xc_math::pow(C453, C454);
        const double C460 = xc_math::pow(C453, C455);
        const double C461 = C456 / C460;
        const double C462 = xc_math::pow(C458, C454);
        const double C463 = 3. * C462;
        const double C464 = xc_math::pow(C461, 2);
        const double C465 = 0.0084 * C464;
        const double C466 = C464 + 1.;
        const double C467 = xc_math::sqrt(C466);
        const double C468 = C461 + C467;
        const double C469 = xc_math::log(C468);
        const double C470 = C469 * C457;
        const double C471 = C470 / C460;
        const double C472 = C471 + 1.;
        const double C473 = C465 / C472;
        const double C474 = C463 + C473;
        const double C475 = C452 / C474;
        const double C476 = xc_math::sqrt(C475);
        const double C477 = C476 * C459;
        const double C478 = 2. * C477;
        const double C479 = 0.33 / C478;
        const double C480 = xc_math::pow(C479, 3);
        const double C481 = 4. * C480;
        const double C483 = 1;
        const double C484 = C454 * xc_math::pow(C453, C454 - 1) * C483;
        const double C485 = C455 * xc_math::pow(C453, C455 - 1) * C483;
        const double C486 = (-C485 * xc_math::sqrt(sigmaBb + SigmaGuard)) / xc_math::pow(C460, 2);
        const double C487 = 2 * C461 * C486;
        const double C488 = 0.0084 * C487;
        const double C489 = C487;
        const double C490 = C486 + C489 / (2 * xc_math::sqrt(C466));
        const double C491 = C490 / C468;
        const double C492 = C457 * C491;
        const double C493 = C492 / C460 - C485 * C470 / xc_math::pow(C460, 2);
        const double C494 = C493;
        const double C495 = C488 / C472 - C494 * C465 / xc_math::pow(C472, 2);
        const double C496 = C495;
        const double C497 = (-C496 * C452) / xc_math::pow(C474, 2);
        const double C498 = C497 * C459 / (2 * xc_math::sqrt(C475)) + xc_math::sqrt(C475) * C484;
        const double C499 = 2. * C498;
        const double C500 = -0.33 * C499 / xc_math::pow(C478, 2);
        const double C501 = 3 * xc_math::pow(C479, 2) * C500;
        const double C502 = 4. * C501;
        const double C521 =
            C454 * (C454 - 1) * xc_math::pow(C453, C454 - 2) * xc_math::pow(C483, 2);
        const double C522 =
            C455 * (C455 - 1) * xc_math::pow(C453, C455 - 2) * xc_math::pow(C483, 2);
        const double C523 =
            C485 * C485 * xc_math::sqrt(sigmaBb + SigmaGuard) * 2 * C460 / xc_math::pow(C460, 4) -
            C522 * xc_math::sqrt(sigmaBb + SigmaGuard) / xc_math::pow(C460, 2);
        const double C524 = 2 * xc_math::pow(C486, 2) + 2 * C461 * C523;
        const double C525 = 0.0084 * C524;
        const double C526 = C524;
        const double C527 = (C523 + C526 / (2 * xc_math::sqrt(C466))) -
                            xc_math::pow(C489, 2) /
                                (xc_math::sqrt(C466) * xc_math::pow(2 * xc_math::sqrt(C466), 2));
        const double C528 = C527 / C468 - xc_math::pow(C490, 2) / xc_math::pow(C468, 2);
        const double C529 = C457 * C528;
        const double C530 = ((C529 / C460 + ((-C492) / xc_math::pow(C460, 2) -
                                             (-C485 * C470 * 2 * C460) / xc_math::pow(C460, 4)) *
                                                C485) -
                             C522 * C470 / xc_math::pow(C460, 2)) -
                            C492 * C485 / xc_math::pow(C460, 2);
        const double C531 = C530;
        const double C532 = ((C525 / C472 + ((-C488) / xc_math::pow(C472, 2) -
                                             (-C494 * C465 * 2 * C472) / xc_math::pow(C472, 4)) *
                                                C494) -
                             C531 * C465 / xc_math::pow(C472, 2)) -
                            C488 * C494 / xc_math::pow(C472, 2);
        const double C533 = C532;
        const double C534 = C496 * C496 * C452 * 2 * C474 / xc_math::pow(C474, 4) -
                            C533 * C452 / xc_math::pow(C474, 2);
        const double C535 =
            ((C534 * C459 + C484 * C497) / (2 * xc_math::sqrt(C475)) +
             (C484 / (2 * xc_math::sqrt(C475)) -
              C497 * C459 / (xc_math::sqrt(C475) * xc_math::pow(2 * xc_math::sqrt(C475), 2))) *
                 C497) +
            xc_math::sqrt(C475) * C521;
        const double C536 = 2. * C535;
        const double C537 = -0.33 * C536 / xc_math::pow(C478, 2) -
                            C499 * -0.33 * C499 * 2 * C478 / xc_math::pow(C478, 4);
        const double C538 = 6 * C479 * xc_math::pow(C500, 2) + 3 * xc_math::pow(C479, 2) * C537;
        const double C539 = 4. * C538;
        const double C540 = (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2)));
        const double C541 = (xc_math::sqrt(Pi) * xc_math::erf(C478 / 0.66) + C540) - 0.99 / C478;
        const double C542 = (1. - 2.64 * (C541 + C481) / (6. * C477)) * C455 *
                            xc_math::pow(rhoB, C455 - 1) * 0.0042 * C464;
        const double C543 = (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2)));
        const double C544 = (xc_math::sqrt(Pi) * xc_math::erf(C478 / 0.66) + C543) - 0.99 / C478;
        const double C545 = (1. - 2.64 * (C544 + C481) / (6. * C477)) * 0.0042 * C455 *
                            xc_math::pow(rhoB, C455 - 1);
        const double C546 =
            C455 * (C455 - 1) * xc_math::pow(rhoB, C455 - 2) * (C463 / 2. + 0.0042 * C464 / C472);
        const double C547 = (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2)));
        const double C548 = (xc_math::sqrt(Pi) * xc_math::erf(C478 / 0.66) + C547) - 0.99 / C478;
        const double C549 = C546 * (1. - 2.64 * (C548 + C481) / (6. * C477));
        const double C550 = C494 * C542 / xc_math::pow(C472, 2) - (C487 * C545 / C472 + C549);
        const double C551 =
            C455 * xc_math::pow(rhoB, C455 - 1) * (C463 / 2. + 0.0042 * C464 / C472);
        const double C552 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C478 / 0.66, 2)) /
                            (0.66 * xc_math::sqrt(Pi));
        const double C553 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))) / xc_math::pow(C478, 2);
        const double C554 = C551 * 2.64 * ((C552 + C553) - -0.99 / xc_math::pow(C478, 2));
        const double C555 =
            C455 * xc_math::pow(rhoB, C455 - 1) * (C463 / 2. + 0.0042 * C464 / C472);
        const double C556 = C555 * 2.64 * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))));
        const double C557 = (C550 + C499 * C554 / (6. * C477)) + C502 * C556 / (6. * C477);
        const double C558 =
            C455 * xc_math::pow(rhoB, C455 - 1) * (C463 / 2. + 0.0042 * C464 / C472);
        const double C559 =
            (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))) * -8. * C479;
        const double C560 =
            C500 * C558 * -2.64 * C559 / (xc_math::pow(4. * xc_math::pow(C479, 2), 2) * 6. * C477);
        const double C561 =
            C455 * xc_math::pow(rhoB, C455 - 1) * (C463 / 2. + 0.0042 * C464 / C472);
        const double C562 = (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2)));
        const double C563 = (xc_math::sqrt(Pi) * xc_math::erf(C478 / 0.66) + C562) - 0.99 / C478;
        const double C564 = C498 * C561 * 0.1584e2 * (C563 + C481) / xc_math::pow(6. * C477, 2);
        const double C565 = (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2)));
        const double C566 = (xc_math::sqrt(Pi) * xc_math::erf(C478 / 0.66) + C565) - 0.99 / C478;
        const double C567 =
            (1. - 2.64 * (C566 + C481) / (6. * C477)) * xc_math::pow(rhoB, C455) * 0.0042 * C464;
        const double C568 = (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2)));
        const double C569 = (xc_math::sqrt(Pi) * xc_math::erf(C478 / 0.66) + C568) - 0.99 / C478;
        const double C570 =
            C567 / xc_math::pow(C472, 2) - C498 * 0. * (C569 + C481) / xc_math::pow(6. * C477, 2);
        const double C571 =
            C455 * xc_math::pow(rhoB, C455 - 1) * (C463 / 2. + 0.0042 * C464 / C472);
        const double C572 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C478 / 0.66, 2)) /
                            (0.66 * xc_math::sqrt(Pi));
        const double C573 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))) / xc_math::pow(C478, 2);
        const double C574 = C571 * 2.64 * ((C572 + C573) - -0.99 / xc_math::pow(C478, 2));
        const double C575 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C478 / 0.66, 2)) /
                            (0.66 * xc_math::sqrt(Pi));
        const double C576 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))) / xc_math::pow(C478, 2);
        const double C577 =
            xc_math::pow(rhoB, C455) * 2.64 * ((C575 + C576) - -0.99 / xc_math::pow(C478, 2));
        const double C578 = C574 / (6. * C477) + C487 * 0.0042 * C577 / (6. * C477 * C472);
        const double C579 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C478 / 0.66, 2)) /
                            (0.66 * xc_math::sqrt(Pi));
        const double C580 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))) / xc_math::pow(C478, 2);
        const double C581 = xc_math::pow(rhoB, C455) * 0.0042 * C464 * 2.64 *
                            ((C579 + C580) - -0.99 / xc_math::pow(C478, 2));
        const double C582 = C578 - C494 * C581 / (6. * C477 * xc_math::pow(C472, 2));
        const double C583 = xc_math::pow(rhoB, C455) * (C463 / 2. + 0.0042 * C464 / C472);
        const double C584 = -2 * xc_math::exp(-xc_math::pow(C478 / 0.66, 2)) * 2 * C478;
        const double C585 = -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))) * 2 * C478;
        const double C586 = xc_math::sqrt(Pi) * C584 / (0.287496 * xc_math::sqrt(Pi)) -
                            C585 / xc_math::pow(C478, 4);
        const double C587 = 2.64 * (C586 - (- -1.98 * C478) / xc_math::pow(C478, 4));
        const double C588 = xc_math::pow(rhoB, C455) * (C463 / 2. + 0.0042 * C464 / C472);
        const double C589 = 1.7424 * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))) * -8. * C479;
        const double C590 =
            xc_math::pow(C478, 2) * xc_math::pow(4. * xc_math::pow(C479, 2), 2) * 6. * C477;
        const double C591 = (C582 + C499 * C583 * C587 / (6. * C477)) + C500 * C588 * C589 / C590;
        const double C592 = xc_math::pow(rhoB, C455) * (C463 / 2. + 0.0042 * C464 / C472);
        const double C593 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C478 / 0.66, 2)) /
                            (0.66 * xc_math::sqrt(Pi));
        const double C594 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))) / xc_math::pow(C478, 2);
        const double C595 = C592 * 0.1584e2 * ((C593 + C594) - -0.99 / xc_math::pow(C478, 2));
        const double C596 = (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2)));
        const double C597 = (xc_math::sqrt(Pi) * xc_math::erf(C478 / 0.66) + C596) - 0.99 / C478;
        const double C598 = C498 * (C595 + 0. * (C597 + C481)) / xc_math::pow(6. * C477, 2);
        const double C599 = (((C557 + C560) - C564) + C570 * C531) + (C591 - C598) * C499;
        const double C600 =
            C455 * xc_math::pow(rhoB, C455 - 1) * (C463 / 2. + 0.0042 * C464 / C472);
        const double C601 = C600 * 2.64 * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))));
        const double C602 = xc_math::pow(rhoB, C455) * 2.64 *
                            (1 - xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))));
        const double C603 = C601 / (6. * C477) + C487 * 0.0042 * C602 / (6. * C477 * C472);
        const double C604 = xc_math::pow(rhoB, C455) * 0.0042 * C464 * 2.64 *
                            (1 - xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))));
        const double C605 = C603 - C494 * C604 / (6. * C477 * xc_math::pow(C472, 2));
        const double C606 = xc_math::pow(rhoB, C455) * (C463 / 2. + 0.0042 * C464 / C472);
        const double C607 = 2.64 * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))) * -8. * C479;
        const double C608 =
            C500 * C606 * C607 / (xc_math::pow(4. * xc_math::pow(C479, 2), 2) * 6. * C477);
        const double C609 = xc_math::pow(rhoB, C455) * (C463 / 2. + 0.0042 * C464 / C472);
        const double C610 =
            C609 * 0.1584e2 * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))));
        const double C611 = (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2)));
        const double C612 = (xc_math::sqrt(Pi) * xc_math::erf(C478 / 0.66) + C611) - 0.99 / C478;
        const double C613 = C498 * (C610 + 0. * (C612 + C481)) / xc_math::pow(6. * C477, 2);
        const double C614 =
            C455 * xc_math::pow(rhoB, C455 - 1) * (C463 / 2. + 0.0042 * C464 / C472);
        const double C615 =
            (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))) * -8. * C479;
        const double C616 =
            C614 * -2.64 * C615 / (xc_math::pow(4. * xc_math::pow(C479, 2), 2) * 6. * C477);
        const double C617 =
            (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))) * -8. * C479;
        const double C618 = C487 * 0.0042 * xc_math::pow(rhoB, C455) * -2.64 * C617 /
                            (xc_math::pow(4. * xc_math::pow(C479, 2), 2) * 6. * C477 * C472);
        const double C619 =
            (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))) * -8. * C479;
        const double C620 = C494 * xc_math::pow(rhoB, C455) * 0.0042 * C464 * -2.64 * C619;
        const double C621 =
            xc_math::pow(4. * xc_math::pow(C479, 2), 2) * 6. * C477 * xc_math::pow(C472, 2);
        const double C622 = xc_math::pow(rhoB, C455) * (C463 / 2. + 0.0042 * C464 / C472);
        const double C623 = 1.7424 * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))) * -8. * C479;
        const double C624 =
            xc_math::pow(4. * xc_math::pow(C479, 2), 2) * xc_math::pow(C478, 2) * 6. * C477;
        const double C625 = ((C616 + C618) - C620 / C621) + C499 * C622 * C623 / C624;
        const double C626 = xc_math::pow(rhoB, C455) * (C463 / 2. + 0.0042 * C464 / C472);
        const double C627 = 2.64 * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))) * -8. * C479;
        const double C628 =
            C502 * C626 * C627 / (xc_math::pow(4. * xc_math::pow(C479, 2), 2) * 6. * C477);
        const double C629 = xc_math::pow(rhoB, C455) * (C463 / 2. + 0.0042 * C464 / C472);
        const double C630 = C479 * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))) * -8. * C479;
        const double C631 = -8. * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))) +
                            8. * C630 / xc_math::pow(4. * xc_math::pow(C479, 2), 2);
        const double C632 = C500 * C629 * -2.64 * (0.66 / C478 - C481) * C631;
        const double C633 = xc_math::pow(4. * xc_math::pow(C479, 2), 2) * 6. * C477 * C632;
        const double C634 = xc_math::pow(rhoB, C455) * (C463 / 2. + 0.0042 * C464 / C472);
        const double C635 =
            (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))) * -8. * C479;
        const double C636 = 16. * C479 * 4. * xc_math::pow(C479, 2) * 6. * C477;
        const double C637 = C633 - C500 * C634 * -2.64 * C635 * C636;
        const double C638 =
            C637 / xc_math::pow(xc_math::pow(4. * xc_math::pow(C479, 2), 2) * 6. * C477, 2);
        const double C639 = xc_math::pow(rhoB, C455) * (C463 / 2. + 0.0042 * C464 / C472);
        const double C640 =
            (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))) * -8. * C479;
        const double C641 = C639 * -0.1584e2 * C640 / xc_math::pow(4. * xc_math::pow(C479, 2), 2);
        const double C642 = (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2)));
        const double C643 = (xc_math::sqrt(Pi) * xc_math::erf(C478 / 0.66) + C642) - 0.99 / C478;
        const double C644 = C498 * (C641 + 0. * (C643 + C481)) / xc_math::pow(6. * C477, 2);
        const double C645 =
            (C599 + ((C605 + C608) - C613) * C502) + (((C625 + C628) + C638) - C644) * C500;
        const double C646 = (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2)));
        const double C647 = (xc_math::sqrt(Pi) * xc_math::erf(C478 / 0.66) + C646) - 0.99 / C478;
        const double C648 = xc_math::pow(rhoB, C455) * 0.0042 * C464 * 0.1584e2 * (C647 + C481);
        const double C649 = C494 * C648 / (xc_math::pow(6. * C477, 2) * xc_math::pow(C472, 2));
        const double C650 = (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2)));
        const double C651 = (xc_math::sqrt(Pi) * xc_math::erf(C478 / 0.66) + C650) - 0.99 / C478;
        const double C652 = C487 * 0.0042 * xc_math::pow(rhoB, C455) * 0.1584e2 * (C651 + C481);
        const double C653 =
            C455 * xc_math::pow(rhoB, C455 - 1) * (C463 / 2. + 0.0042 * C464 / C472);
        const double C654 = (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2)));
        const double C655 = (xc_math::sqrt(Pi) * xc_math::erf(C478 / 0.66) + C654) - 0.99 / C478;
        const double C656 = C653 * 0.1584e2 * (C655 + C481) / xc_math::pow(6. * C477, 2);
        const double C657 = C649 - (C652 / (xc_math::pow(6. * C477, 2) * C472) + C656);
        const double C658 = xc_math::pow(rhoB, C455) * (C463 / 2. + 0.0042 * C464 / C472);
        const double C659 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C478 / 0.66, 2)) /
                            (0.66 * xc_math::sqrt(Pi));
        const double C660 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))) / xc_math::pow(C478, 2);
        const double C661 = C658 * 2.64 * ((C659 + C660) - -0.99 / xc_math::pow(C478, 2));
        const double C662 = C657 - 6. * C499 * C661 / xc_math::pow(6. * C477, 2);
        const double C663 = xc_math::pow(rhoB, C455) * (C463 / 2. + 0.0042 * C464 / C472);
        const double C664 = C663 * 2.64 * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))));
        const double C665 = C662 - 6. * C502 * C664 / xc_math::pow(6. * C477, 2);
        const double C666 = xc_math::pow(rhoB, C455) * (C463 / 2. + 0.0042 * C464 / C472);
        const double C667 =
            (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))) * -8. * C479;
        const double C668 =
            C500 * C666 * -2.64 * C667 * 6. * xc_math::pow(4. * xc_math::pow(C479, 2), 2);
        const double C669 =
            C668 / xc_math::pow(xc_math::pow(4. * xc_math::pow(C479, 2), 2) * 6. * C477, 2);
        const double C670 = (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2)));
        const double C671 = (xc_math::sqrt(Pi) * xc_math::erf(C478 / 0.66) + C670) - 0.99 / C478;
        const double C672 = xc_math::pow(rhoB, C455) * (C463 / 2. + 0.0042 * C464 / C472);
        const double C673 = (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2)));
        const double C674 = (xc_math::sqrt(Pi) * xc_math::erf(C478 / 0.66) + C673) - 0.99 / C478;
        const double C675 = C498 * C672 * 0.1584e2 * (C674 + C481) * 72. * C477;
        const double C676 = xc_math::pow(6. * C477, 2) * C498 * 0. * (C671 + C481) - C675;
        const double C677 = ((C665 - C669) - C676 / xc_math::pow(6. * C477, 4)) * C498;
        const double C678 = (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2)));
        const double C679 = (xc_math::sqrt(Pi) * xc_math::erf(C478 / 0.66) + C678) - 0.99 / C478;
        const double C680 =
            (1. - 2.64 * (C679 + C481) / (6. * C477)) * 0.0042 * xc_math::pow(rhoB, C455);
        const double C681 = (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2)));
        const double C682 = (xc_math::sqrt(Pi) * xc_math::erf(C478 / 0.66) + C681) - 0.99 / C478;
        const double C683 = (1. - 2.64 * (C682 + C481) / (6. * C477)) * 0.0042 * C455 *
                            xc_math::pow(rhoB, C455 - 1);
        const double C684 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C478 / 0.66, 2)) /
                            (0.66 * xc_math::sqrt(Pi));
        const double C685 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))) / xc_math::pow(C478, 2);
        const double C686 =
            ((C684 + C685) - -0.99 / xc_math::pow(C478, 2)) * 0.0042 * xc_math::pow(rhoB, C455);
        const double C687 = (C494 * C680 / xc_math::pow(C472, 2) - C683 / C472) +
                            C499 * 2.64 * C686 / (C472 * 6. * C477);
        const double C688 = (1 - xc_math::exp(-1. / (4. * xc_math::pow(C479, 2)))) * 0.0042 *
                            xc_math::pow(rhoB, C455);
        const double C689 = C687 + C502 * 2.64 * C688 / (C472 * 6. * C477);
        const double C690 =
            (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))) * -8. * C479;
        const double C691 = C500 * -2.64 * C690 * 0.0042 * xc_math::pow(rhoB, C455) /
                            (C472 * xc_math::pow(4. * xc_math::pow(C479, 2), 2) * 6. * C477);
        const double C692 = (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2)));
        const double C693 = (xc_math::sqrt(Pi) * xc_math::erf(C478 / 0.66) + C692) - 0.99 / C478;
        const double C694 = C498 * 0.1584e2 * (C693 + C481) * 0.0042 * xc_math::pow(rhoB, C455);
        const double C695 = (C689 + C691) - C694 / (C472 * xc_math::pow(6. * C477, 2));
        const double C696 = (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2)));
        const double C697 = (xc_math::sqrt(Pi) * xc_math::erf(C478 / 0.66) + C696) - 0.99 / C478;
        const double C698 =
            (1. - 2.64 * (C697 + C481) / (6. * C477)) * xc_math::pow(rhoB, C455) * 0.0042 * C464;
        const double C699 = (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2)));
        const double C700 = (xc_math::sqrt(Pi) * xc_math::erf(C478 / 0.66) + C699) - 0.99 / C478;
        const double C701 = (1. - 2.64 * (C700 + C481) / (6. * C477)) * C455 *
                            xc_math::pow(rhoB, C455 - 1) * 0.0042 * C464;
        const double C702 = (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2)));
        const double C703 = (xc_math::sqrt(Pi) * xc_math::erf(C478 / 0.66) + C702) - 0.99 / C478;
        const double C704 =
            (1. - 2.64 * (C703 + C481) / (6. * C477)) * 0.0042 * xc_math::pow(rhoB, C455);
        const double C705 = (-C701) / xc_math::pow(C472, 2) - C487 * C704 / xc_math::pow(C472, 2);
        const double C706 = (-C494 * C698 * 2 * C472) / xc_math::pow(C472, 4) - C705;
        const double C707 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C478 / 0.66, 2)) /
                            (0.66 * xc_math::sqrt(Pi));
        const double C708 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))) / xc_math::pow(C478, 2);
        const double C709 = ((C707 + C708) - -0.99 / xc_math::pow(C478, 2)) *
                            xc_math::pow(rhoB, C455) * 0.0042 * C464;
        const double C710 = C499 * -2.64 * C709 / (xc_math::pow(C472, 2) * 6. * C477);
        const double C711 = (1 - xc_math::exp(-1. / (4. * xc_math::pow(C479, 2)))) *
                            xc_math::pow(rhoB, C455) * 0.0042 * C464;
        const double C712 = C502 * -2.64 * C711 / (xc_math::pow(C472, 2) * 6. * C477);
        const double C713 =
            (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))) * -8. * C479;
        const double C714 = C500 * 2.64 * C713 * xc_math::pow(rhoB, C455) * 0.0042 * C464;
        const double C715 =
            xc_math::pow(C472, 2) * xc_math::pow(4. * xc_math::pow(C479, 2), 2) * 6. * C477;
        const double C716 = (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2)));
        const double C717 = (xc_math::sqrt(Pi) * xc_math::erf(C478 / 0.66) + C716) - 0.99 / C478;
        const double C718 = -0.1584e2 * (C717 + C481) * xc_math::pow(rhoB, C455) * 0.0042 * C464;
        const double C719 = C498 * C718 / (xc_math::pow(C472, 2) * xc_math::pow(6. * C477, 2));
        const double C720 =
            ((C645 + C677) + C695 * C487) + ((((C706 + C710) + C712) + C714 / C715) - C719) * C494;
        const double C721 = (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2)));
        const double C722 = (xc_math::sqrt(Pi) * xc_math::erf(C478 / 0.66) + C721) - 0.99 / C478;
        const double C723 =
            (1. - 2.64 * (C722 + C481) / (6. * C477)) * 0.0042 * xc_math::pow(rhoB, C455);
        const double C724 = (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2)));
        const double C725 = (xc_math::sqrt(Pi) * xc_math::erf(C478 / 0.66) + C724) - 0.99 / C478;
        const double C726 = C723 / C472 + C498 * 0. * (C725 + C481) / xc_math::pow(6. * C477, 2);
        const double C727 = xc_math::pow(rhoB, C455) * (C463 / 2. + 0.0042 * C464 / C472);
        const double C728 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C478 / 0.66, 2)) /
                            (0.66 * xc_math::sqrt(Pi));
        const double C729 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))) / xc_math::pow(C478, 2);
        const double C730 = C727 * 2.64 * ((C728 + C729) - -0.99 / xc_math::pow(C478, 2));
        const double C731 = (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2)));
        const double C732 = (xc_math::sqrt(Pi) * xc_math::erf(C478 / 0.66) + C731) - 0.99 / C478;
        const double C733 =
            C730 / (6. * C477) - C498 * 0. * (C732 + C481) / xc_math::pow(6. * C477, 2);
        const double C734 = xc_math::pow(rhoB, C455) * (C463 / 2. + 0.0042 * C464 / C472);
        const double C735 = C734 * 2.64 * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))));
        const double C736 = (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2)));
        const double C737 = (xc_math::sqrt(Pi) * xc_math::erf(C478 / 0.66) + C736) - 0.99 / C478;
        const double C738 =
            C735 / (6. * C477) - C498 * 0. * (C737 + C481) / xc_math::pow(6. * C477, 2);
        const double C739 = xc_math::pow(rhoB, C455) * (C463 / 2. + 0.0042 * C464 / C472);
        const double C740 =
            (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2))) * -8. * C479;
        const double C741 =
            C739 * -2.64 * C740 / (xc_math::pow(4. * xc_math::pow(C479, 2), 2) * 6. * C477);
        const double C742 = (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2)));
        const double C743 = (xc_math::sqrt(Pi) * xc_math::erf(C478 / 0.66) + C742) - 0.99 / C478;
        const double C744 = C741 - C498 * 0. * (C743 + C481) / xc_math::pow(6. * C477, 2);
        const double C745 = (((C720 - C726 * C524) + C733 * C536) + C738 * C539) + C744 * C537;
        const double C746 = (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2)));
        const double C747 = (xc_math::sqrt(Pi) * xc_math::erf(C478 / 0.66) + C746) - 0.99 / C478;
        const double C748 = xc_math::pow(rhoB, C455) * (C463 / 2. + 0.0042 * C464 / C472);
        const double C749 = (0.66 / C478 - C481) * xc_math::exp(-1. / (4. * xc_math::pow(C479, 2)));
        const double C750 = (xc_math::sqrt(Pi) * xc_math::erf(C478 / 0.66) + C749) - 0.99 / C478;
        const double C751 = C498 * 0. * (C747 + C481) + C748 * 0.1584e2 * (C750 + C481);
        upper[5] = C745 - C535 * C751 / xc_math::pow(6. * C477, 2);

        const double C752 = 4. * Pi;
        const double C753 = 9. * Pi;
        const double C754 = rhoB + 1e-16;
        const double C755 = 1. / 3.;
        const double C756 = 4. / 3.;
        const double C757 = 8. / 3.;
        const double C758 = 12. / 3.;
        const double C759 = xc_math::sqrt(sigmaBb);
        const double C760 = 2 * C759;
        const double C761 = 3. / C752;
        const double C762 = xc_math::pow(C754, C755);
        const double C763 = xc_math::pow(C754, C756);
        const double C764 = xc_math::pow(C754, C757);
        const double C765 = xc_math::pow(C754, C758);
        const double C766 = xc_math::pow(rhoB, C756);
        const double C767 = 2. * C764;
        const double C768 = 3. * C764;
        const double C769 = 4. * C762;
        const double C770 = C762 * sigmaBb;
        const double C771 = C759 / C763;
        const double C772 = xc_math::pow(C761, C755);
        const double C773 = -8. * C770;
        const double C774 = 3. * C772;
        const double C775 = C759 * C769;
        const double C776 = C763 * C768;
        const double C777 = excgrid::internal::AsinhOverX(C771);
        const double C778 = excgrid::internal::AsinhOverXDerivX2(C771);
        const double C779 = xc_math::pow(C771, 2);
        const double C780 = 0.0084 * C779;
        const double C781 = C777 * C773;
        const double C782 = C778 * C760;
        const double C783 = C779 * C777;
        const double C784 = C779 + 1.;
        const double C785 = 0.0252 * C783;
        const double C786 = C782 * C775;
        const double C787 = C781 / C776;
        const double C788 = xc_math::sqrt(C784);
        const double C789 = C785 + 1.;
        const double C790 = 1. / C788;
        const double C791 = C786 / 3.;
        const double C792 = 2. * C789;
        const double C793 = C777 + C790;
        const double C794 = -C791;
        const double C795 = C780 / C789;
        const double C796 = xc_math::pow(C789, 2);
        const double C797 = C779 * C793;
        const double C798 = C796 * C767;
        const double C799 = C774 + C795;
        const double C800 = C794 / C765;
        const double C801 = 0.0252 * C797;
        const double C802 = C779 * C800;
        const double C803 = C753 / C799;
        const double C804 = C802 + C787;
        const double C805 = C792 - C801;
        const double C806 = xc_math::sqrt(C803);
        const double C807 = C766 * C805;
        const double C808 = C806 * C762;
        const double C809 = 0.0042 * C807;
        const double C810 = 2. * C808;
        const double C811 = 0.33 / C810;
        const double C812 = excgrid::internal::SrB88B0(C811);
        upper[8] =
            -(C798 * (C812 * 0.0042 *
                          (C766 * (0.0504 * C804 -
                                   0.0252 * (C779 * (C800 - C773 / (C776 * 2 * C788 * C784)) +
                                             C793 * C773 / C776)) +
                           C805 * 4. * xc_math::pow(rhoB, C755) / 3.) +
                      (-excgrid::internal::SrB88B1(C811) * 0.66 *
                       (C806 * xc_math::pow(C754, -2. / 3.) / 3. -
                        C762 * 9. * Pi *
                            (C789 * -0.0672 * C770 / C776 - 0.0084 * C779 * 0.0252 * C804) /
                            (C796 * xc_math::pow(C799, 2) * 2 * C806))) /
                          xc_math::pow(C810, 2) * C809) -
              C812 * C809 *
                  (C796 * 16. * xc_math::pow(C754, 5. / 3.) / 3. + 0.0504 * C804 * C789 * C767)) /
            xc_math::pow(C798, 2);

        const double C813 = 4. * Pi;
        const double C814 = 9. * Pi;
        const double C815 = rhoB + 1e-16;
        const double C816 = 1. / 3.;
        const double C817 = 4. / 3.;
        const double C818 = 8. / 3.;
        const double C819 = xc_math::sqrt(sigmaBb);
        const double C820 = 3. / C813;
        const double C821 = xc_math::pow(C815, C816);
        const double C822 = xc_math::pow(C815, C817);
        const double C823 = xc_math::pow(C815, C818);
        const double C824 = xc_math::pow(rhoB, C817);
        const double C825 = 2. * C823;
        const double C826 = C819 / C822;
        const double C827 = xc_math::pow(C820, C816);
        const double C828 = 3. * C827;
        const double C829 = excgrid::internal::AsinhOverX(C826);
        const double C830 = excgrid::internal::AsinhOverXDerivX2(C826);
        const double C831 = xc_math::pow(C826, 2);
        const double C832 = 0.0084 * C831;
        const double C833 = C831 * C829;
        const double C834 = C831 + 1.;
        const double C835 = C829 / C823;
        const double C836 = C830 / C823;
        const double C837 = 0.0252 * C833;
        const double C838 = C831 * C836;
        const double C839 = xc_math::sqrt(C834);
        const double C840 = C837 + 1.;
        const double C841 = C838 + C835;
        const double C842 = 1. / C839;
        const double C843 = 2. * C840;
        const double C844 = C829 + C842;
        const double C845 = C832 / C840;
        const double C846 = xc_math::pow(C840, 2);
        const double C847 = C831 * C844;
        const double C848 = C846 * C825;
        const double C849 = C828 + C845;
        const double C850 = 0.0252 * C847;
        const double C851 = C814 / C849;
        const double C852 = C843 - C850;
        const double C853 = xc_math::sqrt(C851);
        const double C854 = C824 * C852;
        const double C855 = C853 * C821;
        const double C856 = 0.0042 * C854;
        const double C857 = 2. * C855;
        const double C858 = 0.33 / C857;
        const double C859 = excgrid::internal::SrB88B0(C858);
        upper[14] =
            -(C848 * (C859 * 0.0042 * C824 *
                          (0.0504 * C841 -
                           0.0252 * (C831 * (C836 - 1 / (C834 * C839 * 2 * C823)) + C844 / C823)) +
                      (-excgrid::internal::SrB88B1(C858) * -0.66 * C821 * 9. * Pi *
                       (0.0084 * C840 / C823 - 0.0084 * C831 * 0.0252 * C841) /
                       (C846 * xc_math::pow(C849, 2) * 2 * C853)) /
                          xc_math::pow(C857, 2) * C856) -
              C859 * C856 * 0.0504 * C841 * C840 * C825) /
            xc_math::pow(C848, 2);

    } else
    {
        const double C1170 = 4. * Pi;
        const double C1171 = 9. * Pi;
        const double C1172 = rhoB + 1e-16;
        const double C1173 = 1. / 3.;
        const double C1174 = 4. / 3.;
        const double C1175 = xc_math::sqrt(sigmaBb);
        const double C1176 = 0.0252 * C1175;
        const double C1177 = 3. / C1170;
        const double C1178 = xc_math::pow(C1172, C1173);
        const double C1179 = xc_math::pow(C1172, C1174);
        const double C1180 = C1175 / C1179;
        const double C1181 = xc_math::pow(C1177, C1173);
        const double C1182 = 3. * C1181;
        const double C1183 = xc_math::pow(C1180, 2);
        const double C1184 = 0.0084 * C1183;
        const double C1185 = C1183 + 1.;
        const double C1186 = xc_math::sqrt(C1185);
        const double C1187 = C1180 + C1186;
        const double C1188 = xc_math::log(C1187);
        const double C1189 = C1188 * C1176;
        const double C1190 = C1189 / C1179;
        const double C1191 = C1190 + 1.;
        const double C1192 = C1184 / C1191;
        const double C1193 = C1182 + C1192;
        const double C1194 = C1171 / C1193;
        const double C1195 = xc_math::sqrt(C1194);
        const double C1196 = C1195 * C1178;
        const double C1197 = 2. * C1196;
        const double C1198 = C1197 / 0.66;
        const double C1200 = 1;
        const double C1201 = C1173 * xc_math::pow(C1172, C1173 - 1) * C1200;
        const double C1202 = C1174 * xc_math::pow(C1172, C1174 - 1) * C1200;
        const double C1203 =
            (-C1202 * xc_math::sqrt(sigmaBb + SigmaGuard)) / xc_math::pow(C1179, 2);
        const double C1204 = 2 * C1180 * C1203;
        const double C1205 = 0.0084 * C1204;
        const double C1206 = C1204;
        const double C1207 = C1203 + C1206 / (2 * xc_math::sqrt(C1185));
        const double C1208 = C1207 / C1187;
        const double C1209 = C1176 * C1208;
        const double C1210 = C1209 / C1179 - C1202 * C1189 / xc_math::pow(C1179, 2);
        const double C1211 = C1210;
        const double C1212 = C1205 / C1191 - C1211 * C1184 / xc_math::pow(C1191, 2);
        const double C1213 = C1212;
        const double C1214 = (-C1213 * C1171) / xc_math::pow(C1193, 2);
        const double C1215 =
            C1214 * C1178 / (2 * xc_math::sqrt(C1194)) + xc_math::sqrt(C1194) * C1201;
        const double C1216 = 2. * C1215;
        const double C1217 = C1216 / 0.66;
        const double C1234 =
            C1173 * (C1173 - 1) * xc_math::pow(C1172, C1173 - 2) * xc_math::pow(C1200, 2);
        const double C1235 =
            C1174 * (C1174 - 1) * xc_math::pow(C1172, C1174 - 2) * xc_math::pow(C1200, 2);
        const double C1236 = C1202 * C1202 * xc_math::sqrt(sigmaBb + SigmaGuard) * 2 * C1179 /
                                 xc_math::pow(C1179, 4) -
                             C1235 * xc_math::sqrt(sigmaBb + SigmaGuard) / xc_math::pow(C1179, 2);
        const double C1237 = 2 * xc_math::pow(C1203, 2) + 2 * C1180 * C1236;
        const double C1238 = 0.0084 * C1237;
        const double C1239 = C1237;
        const double C1240 = (C1236 + C1239 / (2 * xc_math::sqrt(C1185))) -
                             xc_math::pow(C1206, 2) /
                                 (xc_math::sqrt(C1185) * xc_math::pow(2 * xc_math::sqrt(C1185), 2));
        const double C1241 = C1240 / C1187 - xc_math::pow(C1207, 2) / xc_math::pow(C1187, 2);
        const double C1242 = C1176 * C1241;
        const double C1243 =
            ((C1242 / C1179 + ((-C1209) / xc_math::pow(C1179, 2) -
                               (-C1202 * C1189 * 2 * C1179) / xc_math::pow(C1179, 4)) *
                                  C1202) -
             C1235 * C1189 / xc_math::pow(C1179, 2)) -
            C1209 * C1202 / xc_math::pow(C1179, 2);
        const double C1244 = C1243;
        const double C1245 =
            ((C1238 / C1191 + ((-C1205) / xc_math::pow(C1191, 2) -
                               (-C1211 * C1184 * 2 * C1191) / xc_math::pow(C1191, 4)) *
                                  C1211) -
             C1244 * C1184 / xc_math::pow(C1191, 2)) -
            C1205 * C1211 / xc_math::pow(C1191, 2);
        const double C1246 = C1245;
        const double C1247 = C1213 * C1213 * C1171 * 2 * C1193 / xc_math::pow(C1193, 4) -
                             C1246 * C1171 / xc_math::pow(C1193, 2);
        const double C1248 =
            ((C1247 * C1178 + C1201 * C1214) / (2 * xc_math::sqrt(C1194)) +
             (C1201 / (2 * xc_math::sqrt(C1194)) -
              C1214 * C1178 / (xc_math::sqrt(C1194) * xc_math::pow(2 * xc_math::sqrt(C1194), 2))) *
                 C1214) +
            xc_math::sqrt(C1194) * C1234;
        const double C1249 = 2. * C1248;
        const double C1250 = C1249 / 0.66;
        const double C1251 = (xc_math::pow(C1198, 2) / 9. - xc_math::pow(C1198, 4) / 60.) +
                             xc_math::pow(C1198, 6) / 420.;
        const double C1252 =
            (C1251 - xc_math::pow(C1198, 8) / 3240.) + xc_math::pow(C1198, 10) / 27720.;
        const double C1253 =
            (C1252 - xc_math::pow(C1198, 12) / 262080.) + xc_math::pow(C1198, 14) / 2721600.;
        const double C1254 =
            (C1253 - xc_math::pow(C1198, 16) / 30844800.) + xc_math::pow(C1198, 18) / 379209600.;
        const double C1255 = (C1254 - xc_math::pow(C1198, 20) / 5029516800.) +
                             xc_math::pow(C1198, 22) / 71610739200.;
        const double C1256 = (C1255 - xc_math::pow(C1198, 24) / 1089728640000.) * C1174 *
                             xc_math::pow(rhoB, C1174 - 1) * 0.0042 * C1183;
        const double C1257 = (xc_math::pow(C1198, 2) / 9. - xc_math::pow(C1198, 4) / 60.) +
                             xc_math::pow(C1198, 6) / 420.;
        const double C1258 =
            (C1257 - xc_math::pow(C1198, 8) / 3240.) + xc_math::pow(C1198, 10) / 27720.;
        const double C1259 =
            (C1258 - xc_math::pow(C1198, 12) / 262080.) + xc_math::pow(C1198, 14) / 2721600.;
        const double C1260 =
            (C1259 - xc_math::pow(C1198, 16) / 30844800.) + xc_math::pow(C1198, 18) / 379209600.;
        const double C1261 = (C1260 - xc_math::pow(C1198, 20) / 5029516800.) +
                             xc_math::pow(C1198, 22) / 71610739200.;
        const double C1262 = (C1261 - xc_math::pow(C1198, 24) / 1089728640000.) * 0.0042 * C1174 *
                             xc_math::pow(rhoB, C1174 - 1);
        const double C1263 = C1174 * (C1174 - 1) * xc_math::pow(rhoB, C1174 - 2) *
                             (C1182 / 2. + 0.0042 * C1183 / C1191);
        const double C1264 = (xc_math::pow(C1198, 2) / 9. - xc_math::pow(C1198, 4) / 60.) +
                             xc_math::pow(C1198, 6) / 420.;
        const double C1265 =
            (C1264 - xc_math::pow(C1198, 8) / 3240.) + xc_math::pow(C1198, 10) / 27720.;
        const double C1266 =
            (C1265 - xc_math::pow(C1198, 12) / 262080.) + xc_math::pow(C1198, 14) / 2721600.;
        const double C1267 =
            (C1266 - xc_math::pow(C1198, 16) / 30844800.) + xc_math::pow(C1198, 18) / 379209600.;
        const double C1268 = (C1267 - xc_math::pow(C1198, 20) / 5029516800.) +
                             xc_math::pow(C1198, 22) / 71610739200.;
        const double C1269 =
            C1204 * C1262 / C1191 + C1263 * (C1268 - xc_math::pow(C1198, 24) / 1089728640000.);
        const double C1270 =
            C1174 * xc_math::pow(rhoB, C1174 - 1) * (C1182 / 2. + 0.0042 * C1183 / C1191);
        const double C1271 =
            (2 * C1198 / 9. - 4 * xc_math::pow(C1198, 3) / 60.) + 6 * xc_math::pow(C1198, 5) / 420.;
        const double C1272 =
            (C1271 - 8 * xc_math::pow(C1198, 7) / 3240.) + 10 * xc_math::pow(C1198, 9) / 27720.;
        const double C1273 = (C1272 - 12 * xc_math::pow(C1198, 11) / 262080.) +
                             14 * xc_math::pow(C1198, 13) / 2721600.;
        const double C1274 = (C1273 - 16 * xc_math::pow(C1198, 15) / 30844800.) +
                             18 * xc_math::pow(C1198, 17) / 379209600.;
        const double C1275 = (C1274 - 20 * xc_math::pow(C1198, 19) / 5029516800.) +
                             22 * xc_math::pow(C1198, 21) / 71610739200.;
        const double C1276 = C1270 * (C1275 - 24 * xc_math::pow(C1198, 23) / 1089728640000.);
        const double C1277 = (C1211 * C1256 / xc_math::pow(C1191, 2) - C1269) - C1276 * C1217;
        const double C1278 = (xc_math::pow(C1198, 2) / 9. - xc_math::pow(C1198, 4) / 60.) +
                             xc_math::pow(C1198, 6) / 420.;
        const double C1279 =
            (C1278 - xc_math::pow(C1198, 8) / 3240.) + xc_math::pow(C1198, 10) / 27720.;
        const double C1280 =
            (C1279 - xc_math::pow(C1198, 12) / 262080.) + xc_math::pow(C1198, 14) / 2721600.;
        const double C1281 =
            (C1280 - xc_math::pow(C1198, 16) / 30844800.) + xc_math::pow(C1198, 18) / 379209600.;
        const double C1282 = (C1281 - xc_math::pow(C1198, 20) / 5029516800.) +
                             xc_math::pow(C1198, 22) / 71610739200.;
        const double C1283 = (C1282 - xc_math::pow(C1198, 24) / 1089728640000.) *
                             xc_math::pow(rhoB, C1174) * 0.0042 * C1183;
        const double C1284 =
            (2 * C1198 / 9. - 4 * xc_math::pow(C1198, 3) / 60.) + 6 * xc_math::pow(C1198, 5) / 420.;
        const double C1285 =
            (C1284 - 8 * xc_math::pow(C1198, 7) / 3240.) + 10 * xc_math::pow(C1198, 9) / 27720.;
        const double C1286 = (C1285 - 12 * xc_math::pow(C1198, 11) / 262080.) +
                             14 * xc_math::pow(C1198, 13) / 2721600.;
        const double C1287 = (C1286 - 16 * xc_math::pow(C1198, 15) / 30844800.) +
                             18 * xc_math::pow(C1198, 17) / 379209600.;
        const double C1288 = (C1287 - 20 * xc_math::pow(C1198, 19) / 5029516800.) +
                             22 * xc_math::pow(C1198, 21) / 71610739200.;
        const double C1289 = (C1288 - 24 * xc_math::pow(C1198, 23) / 1089728640000.) *
                             xc_math::pow(rhoB, C1174) * 0.0042 * C1183;
        const double C1290 =
            (2 * C1198 / 9. - 4 * xc_math::pow(C1198, 3) / 60.) + 6 * xc_math::pow(C1198, 5) / 420.;
        const double C1291 =
            (C1290 - 8 * xc_math::pow(C1198, 7) / 3240.) + 10 * xc_math::pow(C1198, 9) / 27720.;
        const double C1292 = (C1291 - 12 * xc_math::pow(C1198, 11) / 262080.) +
                             14 * xc_math::pow(C1198, 13) / 2721600.;
        const double C1293 = (C1292 - 16 * xc_math::pow(C1198, 15) / 30844800.) +
                             18 * xc_math::pow(C1198, 17) / 379209600.;
        const double C1294 = (C1293 - 20 * xc_math::pow(C1198, 19) / 5029516800.) +
                             22 * xc_math::pow(C1198, 21) / 71610739200.;
        const double C1295 = (C1294 - 24 * xc_math::pow(C1198, 23) / 1089728640000.) * 0.0042 *
                             xc_math::pow(rhoB, C1174);
        const double C1296 =
            C1174 * xc_math::pow(rhoB, C1174 - 1) * (C1182 / 2. + 0.0042 * C1183 / C1191);
        const double C1297 =
            (2 * C1198 / 9. - 4 * xc_math::pow(C1198, 3) / 60.) + 6 * xc_math::pow(C1198, 5) / 420.;
        const double C1298 =
            (C1297 - 8 * xc_math::pow(C1198, 7) / 3240.) + 10 * xc_math::pow(C1198, 9) / 27720.;
        const double C1299 = (C1298 - 12 * xc_math::pow(C1198, 11) / 262080.) +
                             14 * xc_math::pow(C1198, 13) / 2721600.;
        const double C1300 = (C1299 - 16 * xc_math::pow(C1198, 15) / 30844800.) +
                             18 * xc_math::pow(C1198, 17) / 379209600.;
        const double C1301 = (C1300 - 20 * xc_math::pow(C1198, 19) / 5029516800.) +
                             22 * xc_math::pow(C1198, 21) / 71610739200.;
        const double C1302 = C1296 * (C1301 - 24 * xc_math::pow(C1198, 23) / 1089728640000.);
        const double C1303 =
            C1211 * C1289 / xc_math::pow(C1191, 2) - (C1204 * C1295 / C1191 + C1302);
        const double C1304 = xc_math::pow(rhoB, C1174) * (C1182 / 2. + 0.0042 * C1183 / C1191);
        const double C1305 =
            (2 / 9. - 12 * xc_math::pow(C1198, 2) / 60.) + 30 * xc_math::pow(C1198, 4) / 420.;
        const double C1306 =
            (C1305 - 56 * xc_math::pow(C1198, 6) / 3240.) + 90 * xc_math::pow(C1198, 8) / 27720.;
        const double C1307 = (C1306 - 132 * xc_math::pow(C1198, 10) / 262080.) +
                             182 * xc_math::pow(C1198, 12) / 2721600.;
        const double C1308 = (C1307 - 240 * xc_math::pow(C1198, 14) / 30844800.) +
                             306 * xc_math::pow(C1198, 16) / 379209600.;
        const double C1309 = (C1308 - 380 * xc_math::pow(C1198, 18) / 5029516800.) +
                             462 * xc_math::pow(C1198, 20) / 71610739200.;
        const double C1310 = C1304 * (C1309 - 552 * xc_math::pow(C1198, 22) / 1089728640000.);
        const double C1311 =
            (C1277 + C1244 * C1283 / xc_math::pow(C1191, 2)) + (C1303 - C1310 * C1217) * C1217;
        const double C1312 = (xc_math::pow(C1198, 2) / 9. - xc_math::pow(C1198, 4) / 60.) +
                             xc_math::pow(C1198, 6) / 420.;
        const double C1313 =
            (C1312 - xc_math::pow(C1198, 8) / 3240.) + xc_math::pow(C1198, 10) / 27720.;
        const double C1314 =
            (C1313 - xc_math::pow(C1198, 12) / 262080.) + xc_math::pow(C1198, 14) / 2721600.;
        const double C1315 =
            (C1314 - xc_math::pow(C1198, 16) / 30844800.) + xc_math::pow(C1198, 18) / 379209600.;
        const double C1316 = (C1315 - xc_math::pow(C1198, 20) / 5029516800.) +
                             xc_math::pow(C1198, 22) / 71610739200.;
        const double C1317 =
            (C1316 - xc_math::pow(C1198, 24) / 1089728640000.) * 0.0042 * xc_math::pow(rhoB, C1174);
        const double C1318 = (xc_math::pow(C1198, 2) / 9. - xc_math::pow(C1198, 4) / 60.) +
                             xc_math::pow(C1198, 6) / 420.;
        const double C1319 =
            (C1318 - xc_math::pow(C1198, 8) / 3240.) + xc_math::pow(C1198, 10) / 27720.;
        const double C1320 =
            (C1319 - xc_math::pow(C1198, 12) / 262080.) + xc_math::pow(C1198, 14) / 2721600.;
        const double C1321 =
            (C1320 - xc_math::pow(C1198, 16) / 30844800.) + xc_math::pow(C1198, 18) / 379209600.;
        const double C1322 = (C1321 - xc_math::pow(C1198, 20) / 5029516800.) +
                             xc_math::pow(C1198, 22) / 71610739200.;
        const double C1323 = (C1322 - xc_math::pow(C1198, 24) / 1089728640000.) * 0.0042 * C1174 *
                             xc_math::pow(rhoB, C1174 - 1);
        const double C1324 =
            (2 * C1198 / 9. - 4 * xc_math::pow(C1198, 3) / 60.) + 6 * xc_math::pow(C1198, 5) / 420.;
        const double C1325 =
            (C1324 - 8 * xc_math::pow(C1198, 7) / 3240.) + 10 * xc_math::pow(C1198, 9) / 27720.;
        const double C1326 = (C1325 - 12 * xc_math::pow(C1198, 11) / 262080.) +
                             14 * xc_math::pow(C1198, 13) / 2721600.;
        const double C1327 = (C1326 - 16 * xc_math::pow(C1198, 15) / 30844800.) +
                             18 * xc_math::pow(C1198, 17) / 379209600.;
        const double C1328 = (C1327 - 20 * xc_math::pow(C1198, 19) / 5029516800.) +
                             22 * xc_math::pow(C1198, 21) / 71610739200.;
        const double C1329 = (C1328 - 24 * xc_math::pow(C1198, 23) / 1089728640000.) * 0.0042 *
                             xc_math::pow(rhoB, C1174);
        const double C1330 =
            (C1211 * C1317 / xc_math::pow(C1191, 2) - C1323 / C1191) - C1217 * C1329 / C1191;
        const double C1331 = (xc_math::pow(C1198, 2) / 9. - xc_math::pow(C1198, 4) / 60.) +
                             xc_math::pow(C1198, 6) / 420.;
        const double C1332 =
            (C1331 - xc_math::pow(C1198, 8) / 3240.) + xc_math::pow(C1198, 10) / 27720.;
        const double C1333 =
            (C1332 - xc_math::pow(C1198, 12) / 262080.) + xc_math::pow(C1198, 14) / 2721600.;
        const double C1334 =
            (C1333 - xc_math::pow(C1198, 16) / 30844800.) + xc_math::pow(C1198, 18) / 379209600.;
        const double C1335 = (C1334 - xc_math::pow(C1198, 20) / 5029516800.) +
                             xc_math::pow(C1198, 22) / 71610739200.;
        const double C1336 = (C1335 - xc_math::pow(C1198, 24) / 1089728640000.) *
                             xc_math::pow(rhoB, C1174) * 0.0042 * C1183;
        const double C1337 = (-C1211 * C1336 * 2 * C1191) / xc_math::pow(C1191, 4);
        const double C1338 = (xc_math::pow(C1198, 2) / 9. - xc_math::pow(C1198, 4) / 60.) +
                             xc_math::pow(C1198, 6) / 420.;
        const double C1339 =
            (C1338 - xc_math::pow(C1198, 8) / 3240.) + xc_math::pow(C1198, 10) / 27720.;
        const double C1340 =
            (C1339 - xc_math::pow(C1198, 12) / 262080.) + xc_math::pow(C1198, 14) / 2721600.;
        const double C1341 =
            (C1340 - xc_math::pow(C1198, 16) / 30844800.) + xc_math::pow(C1198, 18) / 379209600.;
        const double C1342 = (C1341 - xc_math::pow(C1198, 20) / 5029516800.) +
                             xc_math::pow(C1198, 22) / 71610739200.;
        const double C1343 = (C1342 - xc_math::pow(C1198, 24) / 1089728640000.) * C1174 *
                             xc_math::pow(rhoB, C1174 - 1) * 0.0042 * C1183;
        const double C1344 = (xc_math::pow(C1198, 2) / 9. - xc_math::pow(C1198, 4) / 60.) +
                             xc_math::pow(C1198, 6) / 420.;
        const double C1345 =
            (C1344 - xc_math::pow(C1198, 8) / 3240.) + xc_math::pow(C1198, 10) / 27720.;
        const double C1346 =
            (C1345 - xc_math::pow(C1198, 12) / 262080.) + xc_math::pow(C1198, 14) / 2721600.;
        const double C1347 =
            (C1346 - xc_math::pow(C1198, 16) / 30844800.) + xc_math::pow(C1198, 18) / 379209600.;
        const double C1348 = (C1347 - xc_math::pow(C1198, 20) / 5029516800.) +
                             xc_math::pow(C1198, 22) / 71610739200.;
        const double C1349 =
            (C1348 - xc_math::pow(C1198, 24) / 1089728640000.) * 0.0042 * xc_math::pow(rhoB, C1174);
        const double C1350 =
            (-C1343) / xc_math::pow(C1191, 2) - C1204 * C1349 / xc_math::pow(C1191, 2);
        const double C1351 =
            (2 * C1198 / 9. - 4 * xc_math::pow(C1198, 3) / 60.) + 6 * xc_math::pow(C1198, 5) / 420.;
        const double C1352 =
            (C1351 - 8 * xc_math::pow(C1198, 7) / 3240.) + 10 * xc_math::pow(C1198, 9) / 27720.;
        const double C1353 = (C1352 - 12 * xc_math::pow(C1198, 11) / 262080.) +
                             14 * xc_math::pow(C1198, 13) / 2721600.;
        const double C1354 = (C1353 - 16 * xc_math::pow(C1198, 15) / 30844800.) +
                             18 * xc_math::pow(C1198, 17) / 379209600.;
        const double C1355 = (C1354 - 20 * xc_math::pow(C1198, 19) / 5029516800.) +
                             22 * xc_math::pow(C1198, 21) / 71610739200.;
        const double C1356 = (C1355 - 24 * xc_math::pow(C1198, 23) / 1089728640000.) *
                             xc_math::pow(rhoB, C1174) * 0.0042 * C1183;
        const double C1357 = (C1337 - C1350) - (-C1217 * C1356) / xc_math::pow(C1191, 2);
        const double C1358 = (xc_math::pow(C1198, 2) / 9. - xc_math::pow(C1198, 4) / 60.) +
                             xc_math::pow(C1198, 6) / 420.;
        const double C1359 =
            (C1358 - xc_math::pow(C1198, 8) / 3240.) + xc_math::pow(C1198, 10) / 27720.;
        const double C1360 =
            (C1359 - xc_math::pow(C1198, 12) / 262080.) + xc_math::pow(C1198, 14) / 2721600.;
        const double C1361 =
            (C1360 - xc_math::pow(C1198, 16) / 30844800.) + xc_math::pow(C1198, 18) / 379209600.;
        const double C1362 = (C1361 - xc_math::pow(C1198, 20) / 5029516800.) +
                             xc_math::pow(C1198, 22) / 71610739200.;
        const double C1363 =
            (C1362 - xc_math::pow(C1198, 24) / 1089728640000.) * 0.0042 * xc_math::pow(rhoB, C1174);
        const double C1364 = ((C1311 + C1330 * C1204) + C1357 * C1211) - C1237 * C1363 / C1191;
        const double C1365 = xc_math::pow(rhoB, C1174) * (C1182 / 2. + 0.0042 * C1183 / C1191);
        const double C1366 =
            (2 * C1198 / 9. - 4 * xc_math::pow(C1198, 3) / 60.) + 6 * xc_math::pow(C1198, 5) / 420.;
        const double C1367 =
            (C1366 - 8 * xc_math::pow(C1198, 7) / 3240.) + 10 * xc_math::pow(C1198, 9) / 27720.;
        const double C1368 = (C1367 - 12 * xc_math::pow(C1198, 11) / 262080.) +
                             14 * xc_math::pow(C1198, 13) / 2721600.;
        const double C1369 = (C1368 - 16 * xc_math::pow(C1198, 15) / 30844800.) +
                             18 * xc_math::pow(C1198, 17) / 379209600.;
        const double C1370 = (C1369 - 20 * xc_math::pow(C1198, 19) / 5029516800.) +
                             22 * xc_math::pow(C1198, 21) / 71610739200.;
        const double C1371 = C1365 * (C1370 - 24 * xc_math::pow(C1198, 23) / 1089728640000.);
        upper[5] = C1364 - C1371 * C1250;

        const double C1372 = 4. * Pi;
        const double C1373 = 9. * Pi;
        const double C1374 = rhoB + 1e-16;
        const double C1375 = 1. / 3.;
        const double C1376 = 4. / 3.;
        const double C1377 = 8. / 3.;
        const double C1378 = 12. / 3.;
        const double C1379 = xc_math::sqrt(sigmaBb);
        const double C1380 = 2 * C1379;
        const double C1381 = 3. / C1372;
        const double C1382 = xc_math::pow(C1374, C1375);
        const double C1383 = xc_math::pow(C1374, C1376);
        const double C1384 = xc_math::pow(C1374, C1377);
        const double C1385 = xc_math::pow(C1374, C1378);
        const double C1386 = xc_math::pow(rhoB, C1376);
        const double C1387 = 2. * C1384;
        const double C1388 = 3. * C1384;
        const double C1389 = 4. * C1382;
        const double C1390 = C1382 * sigmaBb;
        const double C1391 = C1379 / C1383;
        const double C1392 = xc_math::pow(C1381, C1375);
        const double C1393 = -8. * C1390;
        const double C1394 = 3. * C1392;
        const double C1395 = C1379 * C1389;
        const double C1396 = C1383 * C1388;
        const double C1397 = excgrid::internal::AsinhOverX(C1391);
        const double C1398 = excgrid::internal::AsinhOverXDerivX2(C1391);
        const double C1399 = xc_math::pow(C1391, 2);
        const double C1400 = 0.0084 * C1399;
        const double C1401 = C1397 * C1393;
        const double C1402 = C1398 * C1380;
        const double C1403 = C1399 * C1397;
        const double C1404 = C1399 + 1.;
        const double C1405 = 0.0252 * C1403;
        const double C1406 = C1402 * C1395;
        const double C1407 = C1401 / C1396;
        const double C1408 = xc_math::sqrt(C1404);
        const double C1409 = C1405 + 1.;
        const double C1410 = 1. / C1408;
        const double C1411 = C1406 / 3.;
        const double C1412 = 2. * C1409;
        const double C1413 = C1397 + C1410;
        const double C1414 = -C1411;
        const double C1415 = C1400 / C1409;
        const double C1416 = xc_math::pow(C1409, 2);
        const double C1417 = C1399 * C1413;
        const double C1418 = C1416 * C1387;
        const double C1419 = C1394 + C1415;
        const double C1420 = C1414 / C1385;
        const double C1421 = 0.0252 * C1417;
        const double C1422 = C1399 * C1420;
        const double C1423 = C1373 / C1419;
        const double C1424 = C1422 + C1407;
        const double C1425 = C1412 - C1421;
        const double C1426 = xc_math::sqrt(C1423);
        const double C1427 = C1386 * C1425;
        const double C1428 = C1426 * C1382;
        const double C1429 = 0.0042 * C1427;
        const double C1430 = 2. * C1428;
        const double C1431 = 0.33 / C1430;
        const double C1432 = excgrid::internal::SrB88B0(C1431);
        upper[8] =
            -(C1418 *
                  (C1432 * 0.0042 *
                       (C1386 * (0.0504 * C1424 -
                                 0.0252 * (C1399 * (C1420 - C1393 / (C1396 * 2 * C1408 * C1404)) +
                                           C1413 * C1393 / C1396)) +
                        C1425 * 4. * xc_math::pow(rhoB, C1375) / 3.) +
                   (-excgrid::internal::SrB88B1(C1431) * 0.66 *
                    (C1426 * xc_math::pow(C1374, -2. / 3.) / 3. -
                     C1382 * 9. * Pi *
                         (C1409 * -0.0672 * C1390 / C1396 - 0.0084 * C1399 * 0.0252 * C1424) /
                         (C1416 * xc_math::pow(C1419, 2) * 2 * C1426))) /
                       xc_math::pow(C1430, 2) * C1429) -
              C1432 * C1429 *
                  (C1416 * 16. * xc_math::pow(C1374, 5. / 3.) / 3. +
                   0.0504 * C1424 * C1409 * C1387)) /
            xc_math::pow(C1418, 2);

        const double C1433 = 4. * Pi;
        const double C1434 = 9. * Pi;
        const double C1435 = rhoB + 1e-16;
        const double C1436 = 1. / 3.;
        const double C1437 = 4. / 3.;
        const double C1438 = 8. / 3.;
        const double C1439 = xc_math::sqrt(sigmaBb);
        const double C1440 = 3. / C1433;
        const double C1441 = xc_math::pow(C1435, C1436);
        const double C1442 = xc_math::pow(C1435, C1437);
        const double C1443 = xc_math::pow(C1435, C1438);
        const double C1444 = xc_math::pow(rhoB, C1437);
        const double C1445 = 2. * C1443;
        const double C1446 = C1439 / C1442;
        const double C1447 = xc_math::pow(C1440, C1436);
        const double C1448 = 3. * C1447;
        const double C1449 = excgrid::internal::AsinhOverX(C1446);
        const double C1450 = excgrid::internal::AsinhOverXDerivX2(C1446);
        const double C1451 = xc_math::pow(C1446, 2);
        const double C1452 = 0.0084 * C1451;
        const double C1453 = C1451 * C1449;
        const double C1454 = C1451 + 1.;
        const double C1455 = C1449 / C1443;
        const double C1456 = C1450 / C1443;
        const double C1457 = 0.0252 * C1453;
        const double C1458 = C1451 * C1456;
        const double C1459 = xc_math::sqrt(C1454);
        const double C1460 = C1457 + 1.;
        const double C1461 = C1458 + C1455;
        const double C1462 = 1. / C1459;
        const double C1463 = 2. * C1460;
        const double C1464 = C1449 + C1462;
        const double C1465 = C1452 / C1460;
        const double C1466 = xc_math::pow(C1460, 2);
        const double C1467 = C1451 * C1464;
        const double C1468 = C1466 * C1445;
        const double C1469 = C1448 + C1465;
        const double C1470 = 0.0252 * C1467;
        const double C1471 = C1434 / C1469;
        const double C1472 = C1463 - C1470;
        const double C1473 = xc_math::sqrt(C1471);
        const double C1474 = C1444 * C1472;
        const double C1475 = C1473 * C1441;
        const double C1476 = 0.0042 * C1474;
        const double C1477 = 2. * C1475;
        const double C1478 = 0.33 / C1477;
        const double C1479 = excgrid::internal::SrB88B0(C1478);
        upper[14] = -(C1468 * (C1479 * 0.0042 * C1444 *
                                   (0.0504 * C1461 -
                                    0.0252 * (C1451 * (C1456 - 1 / (C1454 * C1459 * 2 * C1443)) +
                                              C1464 / C1443)) +
                               (-excgrid::internal::SrB88B1(C1478) * -0.66 * C1441 * 9. * Pi *
                                (0.0084 * C1460 / C1443 - 0.0084 * C1451 * 0.0252 * C1461) /
                                (C1466 * xc_math::pow(C1469, 2) * 2 * C1473)) /
                                   xc_math::pow(C1477, 2) * C1476) -
                      C1479 * C1476 * 0.0504 * C1461 * C1460 * C1445) /
                    xc_math::pow(C1468, 2);
    }
}

EXCGRID_HD void SrBecke88ExchangeW033ThirdDerivatives(double rhoA,
                                                      double rhoB,
                                                      double sigmaAa,
                                                      double sigmaAb,
                                                      double sigmaBb,
                                                      PointThirdDerivativeTensor& tensor) {
    (void)sigmaAb;

    [[maybe_unused]] constexpr double Pi = 3.14159265358979323846;
    [[maybe_unused]] constexpr double SigmaGuard = 1e-45;

    if (rhoA + rhoB < 2. * std::numeric_limits<double>::epsilon())
    {
        return;
    }

    tensor.upper[0] = 0.;
    tensor.upper[1] = 0.;
    tensor.upper[2] = 0.;
    tensor.upper[3] = 0.;
    tensor.upper[4] = 0.;
    tensor.upper[5] = 0.;
    tensor.upper[6] = 0.;
    tensor.upper[7] = 0.;
    tensor.upper[8] = 0.;
    tensor.upper[9] = 0.;
    tensor.upper[10] = 0.;
    tensor.upper[11] = 0.;
    tensor.upper[12] = 0.;
    tensor.upper[13] = 0.;
    tensor.upper[14] = 0.;
    tensor.upper[15] = 0.;
    tensor.upper[16] = 0.;
    tensor.upper[17] = 0.;
    tensor.upper[18] = 0.;
    tensor.upper[19] = 0.;
    tensor.upper[20] = 0.;
    tensor.upper[21] = 0.;
    tensor.upper[22] = 0.;
    tensor.upper[23] = 0.;
    tensor.upper[24] = 0.;
    tensor.upper[25] = 0.;
    tensor.upper[26] = 0.;
    tensor.upper[27] = 0.;
    tensor.upper[28] = 0.;
    tensor.upper[29] = 0.;
    tensor.upper[30] = 0.;
    tensor.upper[31] = 0.;
    tensor.upper[32] = 0.;
    tensor.upper[33] = 0.;
    tensor.upper[34] = 0.;

    if (0.33 /
            (2. *
             xc_math::sqrt(
                 9. * Pi /
                 (3. * xc_math::pow(3. / (4. * Pi), 1. / 3.) +
                  0.0084 *
                      xc_math::pow(xc_math::sqrt(sigmaAa) / xc_math::pow(rhoA + 1e-16, 4. / 3.),
                                   2) /
                      (xc_math::log(
                           xc_math::sqrt(sigmaAa) / xc_math::pow(rhoA + 1e-16, 4. / 3.) +
                           xc_math::sqrt(xc_math::pow(xc_math::sqrt(sigmaAa) /
                                                          xc_math::pow(rhoA + 1e-16, 4. / 3.),
                                                      2) +
                                         1.)) *
                           0.0252 * xc_math::sqrt(sigmaAa) / xc_math::pow(rhoA + 1e-16, 4. / 3.) +
                       1.))) *
             xc_math::pow(rhoA + 1e-16, 1. / 3.)) <
        1.)
    {
        const double C1882 = 4. * Pi;
        const double C1883 = 9. * Pi;
        const double C1884 = rhoA + 1e-16;
        const double C1885 = 1. / 3.;
        const double C1886 = 4. / 3.;
        const double C1887 = xc_math::sqrt(sigmaAa);
        const double C1888 = 0.0252 * C1887;
        const double C1889 = 3. / C1882;
        const double C1890 = xc_math::pow(C1884, C1885);
        const double C1891 = xc_math::pow(C1884, C1886);
        const double C1892 = C1887 / C1891;
        const double C1893 = xc_math::pow(C1889, C1885);
        const double C1894 = 3. * C1893;
        const double C1895 = xc_math::pow(C1892, 2);
        const double C1896 = 0.0084 * C1895;
        const double C1897 = C1895 + 1.;
        const double C1898 = xc_math::sqrt(C1897);
        const double C1899 = C1892 + C1898;
        const double C1900 = xc_math::log(C1899);
        const double C1901 = C1900 * C1888;
        const double C1902 = C1901 / C1891;
        const double C1903 = C1902 + 1.;
        const double C1904 = C1896 / C1903;
        const double C1905 = C1894 + C1904;
        const double C1906 = C1883 / C1905;
        const double C1907 = xc_math::sqrt(C1906);
        const double C1908 = C1907 * C1890;
        const double C1909 = 2. * C1908;
        const double C1910 = 0.33 / C1909;
        const double C1911 = xc_math::pow(C1910, 3);
        const double C1912 = 4. * C1911;
        const double C1914 = 1;
        const double C1915 = C1885 * xc_math::pow(C1884, C1885 - 1) * C1914;
        const double C1916 = C1886 * xc_math::pow(C1884, C1886 - 1) * C1914;
        const double C1917 =
            (-C1916 * xc_math::sqrt(sigmaAa + SigmaGuard)) / xc_math::pow(C1891, 2);
        const double C1918 = 2 * C1892 * C1917;
        const double C1919 = 0.0084 * C1918;
        const double C1920 = C1918;
        const double C1921 = C1917 + C1920 / (2 * xc_math::sqrt(C1897));
        const double C1922 = C1921 / C1899;
        const double C1923 = C1888 * C1922;
        const double C1924 = C1923 / C1891 - C1916 * C1901 / xc_math::pow(C1891, 2);
        const double C1925 = C1924;
        const double C1926 = C1919 / C1903 - C1925 * C1896 / xc_math::pow(C1903, 2);
        const double C1927 = C1926;
        const double C1928 = (-C1927 * C1883) / xc_math::pow(C1905, 2);
        const double C1929 =
            C1928 * C1890 / (2 * xc_math::sqrt(C1906)) + xc_math::sqrt(C1906) * C1915;
        const double C1930 = 2. * C1929;
        const double C1931 = -0.33 * C1930 / xc_math::pow(C1909, 2);
        const double C1932 = 3 * xc_math::pow(C1910, 2) * C1931;
        const double C1933 = 4. * C1932;
        const double C2190 =
            C1885 * (C1885 - 1) * xc_math::pow(C1884, C1885 - 2) * xc_math::pow(C1914, 2);
        const double C2191 =
            C1886 * (C1886 - 1) * xc_math::pow(C1884, C1886 - 2) * xc_math::pow(C1914, 2);
        const double C2192 = C1916 * C1916 * xc_math::sqrt(sigmaAa + SigmaGuard) * 2 * C1891 /
                                 xc_math::pow(C1891, 4) -
                             C2191 * xc_math::sqrt(sigmaAa + SigmaGuard) / xc_math::pow(C1891, 2);
        const double C2193 = 2 * xc_math::pow(C1917, 2) + 2 * C1892 * C2192;
        const double C2194 = 0.0084 * C2193;
        const double C2195 = C2193;
        const double C2196 = (C2192 + C2195 / (2 * xc_math::sqrt(C1897))) -
                             xc_math::pow(C1920, 2) /
                                 (xc_math::sqrt(C1897) * xc_math::pow(2 * xc_math::sqrt(C1897), 2));
        const double C2197 = C2196 / C1899 - xc_math::pow(C1921, 2) / xc_math::pow(C1899, 2);
        const double C2198 = C1888 * C2197;
        const double C2199 =
            ((C2198 / C1891 + ((-C1923) / xc_math::pow(C1891, 2) -
                               (-C1916 * C1901 * 2 * C1891) / xc_math::pow(C1891, 4)) *
                                  C1916) -
             C2191 * C1901 / xc_math::pow(C1891, 2)) -
            C1923 * C1916 / xc_math::pow(C1891, 2);
        const double C2200 = C2199;
        const double C2201 =
            ((C2194 / C1903 + ((-C1919) / xc_math::pow(C1903, 2) -
                               (-C1925 * C1896 * 2 * C1903) / xc_math::pow(C1903, 4)) *
                                  C1925) -
             C2200 * C1896 / xc_math::pow(C1903, 2)) -
            C1919 * C1925 / xc_math::pow(C1903, 2);
        const double C2202 = C2201;
        const double C2203 = C1927 * C1927 * C1883 * 2 * C1905 / xc_math::pow(C1905, 4) -
                             C2202 * C1883 / xc_math::pow(C1905, 2);
        const double C2204 =
            ((C2203 * C1890 + C1915 * C1928) / (2 * xc_math::sqrt(C1906)) +
             (C1915 / (2 * xc_math::sqrt(C1906)) -
              C1928 * C1890 / (xc_math::sqrt(C1906) * xc_math::pow(2 * xc_math::sqrt(C1906), 2))) *
                 C1928) +
            xc_math::sqrt(C1906) * C2190;
        const double C2205 = 2. * C2204;
        const double C2206 = -0.33 * C2205 / xc_math::pow(C1909, 2) -
                             C1930 * -0.33 * C1930 * 2 * C1909 / xc_math::pow(C1909, 4);
        const double C2207 =
            6 * C1910 * xc_math::pow(C1931, 2) + 3 * xc_math::pow(C1910, 2) * C2206;
        const double C2208 = 4. * C2207;
        const double C1952 =
            C1885 * (C1885 - 1) * xc_math::pow(C1884, C1885 - 2) * xc_math::pow(C1914, 2);
        const double C1953 =
            C1886 * (C1886 - 1) * xc_math::pow(C1884, C1886 - 2) * xc_math::pow(C1914, 2);
        const double C1954 = C1916 * C1916 * xc_math::sqrt(sigmaAa + SigmaGuard) * 2 * C1891 /
                                 xc_math::pow(C1891, 4) -
                             C1953 * xc_math::sqrt(sigmaAa + SigmaGuard) / xc_math::pow(C1891, 2);
        const double C1955 = 2 * xc_math::pow(C1917, 2) + 2 * C1892 * C1954;
        const double C1956 = 0.0084 * C1955;
        const double C1957 = C1955;
        const double C1958 = (C1954 + C1957 / (2 * xc_math::sqrt(C1897))) -
                             xc_math::pow(C1920, 2) /
                                 (xc_math::sqrt(C1897) * xc_math::pow(2 * xc_math::sqrt(C1897), 2));
        const double C1959 = C1958 / C1899 - xc_math::pow(C1921, 2) / xc_math::pow(C1899, 2);
        const double C1960 = C1888 * C1959;
        const double C1961 =
            ((C1960 / C1891 + ((-C1923) / xc_math::pow(C1891, 2) -
                               (-C1916 * C1901 * 2 * C1891) / xc_math::pow(C1891, 4)) *
                                  C1916) -
             C1953 * C1901 / xc_math::pow(C1891, 2)) -
            C1923 * C1916 / xc_math::pow(C1891, 2);
        const double C1962 = C1961;
        const double C1963 =
            ((C1956 / C1903 + ((-C1919) / xc_math::pow(C1903, 2) -
                               (-C1925 * C1896 * 2 * C1903) / xc_math::pow(C1903, 4)) *
                                  C1925) -
             C1962 * C1896 / xc_math::pow(C1903, 2)) -
            C1919 * C1925 / xc_math::pow(C1903, 2);
        const double C1964 = C1963;
        const double C1965 = C1927 * C1927 * C1883 * 2 * C1905 / xc_math::pow(C1905, 4) -
                             C1964 * C1883 / xc_math::pow(C1905, 2);
        const double C1966 =
            ((C1965 * C1890 + C1915 * C1928) / (2 * xc_math::sqrt(C1906)) +
             (C1915 / (2 * xc_math::sqrt(C1906)) -
              C1928 * C1890 / (xc_math::sqrt(C1906) * xc_math::pow(2 * xc_math::sqrt(C1906), 2))) *
                 C1928) +
            xc_math::sqrt(C1906) * C1952;
        const double C1967 = 2. * C1966;
        const double C1968 = -0.33 * C1967 / xc_math::pow(C1909, 2) -
                             C1930 * -0.33 * C1930 * 2 * C1909 / xc_math::pow(C1909, 4);
        const double C1969 =
            6 * C1910 * xc_math::pow(C1931, 2) + 3 * xc_math::pow(C1910, 2) * C1968;
        const double C1970 = 4. * C1969;
        const double C1971 =
            (0.66 / C1909 - C1912) * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)));
        const double C1972 =
            (xc_math::sqrt(Pi) * xc_math::erf(C1909 / 0.66) + C1971) - 0.99 / C1909;
        const double C1973 = (1. - 2.64 * (C1972 + C1912) / (6. * C1908)) * C1886 *
                             xc_math::pow(rhoA, C1886 - 1) * 0.0042 * C1895;
        const double C1974 =
            (0.66 / C1909 - C1912) * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)));
        const double C1975 =
            (xc_math::sqrt(Pi) * xc_math::erf(C1909 / 0.66) + C1974) - 0.99 / C1909;
        const double C1976 = (1. - 2.64 * (C1975 + C1912) / (6. * C1908)) * 0.0042 * C1886 *
                             xc_math::pow(rhoA, C1886 - 1);
        const double C1977 = C1886 * (C1886 - 1) * xc_math::pow(rhoA, C1886 - 2) *
                             (C1894 / 2. + 0.0042 * C1895 / C1903);
        const double C1978 =
            (0.66 / C1909 - C1912) * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)));
        const double C1979 =
            (xc_math::sqrt(Pi) * xc_math::erf(C1909 / 0.66) + C1978) - 0.99 / C1909;
        const double C1982 =
            C1886 * xc_math::pow(rhoA, C1886 - 1) * (C1894 / 2. + 0.0042 * C1895 / C1903);
        const double C1983 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2));
        const double C1984 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) / xc_math::pow(C1909, 2);
        const double C1985 =
            (C1983 / (0.66 * xc_math::sqrt(Pi)) + C1984) - -0.99 / xc_math::pow(C1909, 2);
        const double C1987 =
            C1886 * xc_math::pow(rhoA, C1886 - 1) * (C1894 / 2. + 0.0042 * C1895 / C1903);
        const double C1988 = C1987 * 2.64 * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))));
        const double C1989 =
            C1886 * xc_math::pow(rhoA, C1886 - 1) * (C1894 / 2. + 0.0042 * C1895 / C1903);
        const double C1990 = (0.66 / C1909 - C1912) *
                             xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910;
        const double C1992 =
            C1886 * xc_math::pow(rhoA, C1886 - 1) * (C1894 / 2. + 0.0042 * C1895 / C1903);
        const double C1993 =
            (0.66 / C1909 - C1912) * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)));
        const double C1994 =
            (xc_math::sqrt(Pi) * xc_math::erf(C1909 / 0.66) + C1993) - 0.99 / C1909;
        const double C1996 =
            (0.66 / C1909 - C1912) * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)));
        const double C1997 =
            (xc_math::sqrt(Pi) * xc_math::erf(C1909 / 0.66) + C1996) - 0.99 / C1909;
        const double C1998 = (1. - 2.64 * (C1997 + C1912) / (6. * C1908)) *
                             xc_math::pow(rhoA, C1886) * 0.0042 * C1895;
        const double C1999 =
            (0.66 / C1909 - C1912) * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)));
        const double C2000 =
            (xc_math::sqrt(Pi) * xc_math::erf(C1909 / 0.66) + C1999) - 0.99 / C1909;
        const double C2001 = C1998 / xc_math::pow(C1903, 2) -
                             C1929 * 0. * (C2000 + C1912) / xc_math::pow(6. * C1908, 2);
        const double C2003 =
            C1886 * xc_math::pow(rhoA, C1886 - 1) * (C1894 / 2. + 0.0042 * C1895 / C1903);
        const double C2004 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2));
        const double C2005 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) / xc_math::pow(C1909, 2);
        const double C2006 =
            (C2004 / (0.66 * xc_math::sqrt(Pi)) + C2005) - -0.99 / xc_math::pow(C1909, 2);
        const double C2007 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2));
        const double C2008 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) / xc_math::pow(C1909, 2);
        const double C2009 =
            (C2007 / (0.66 * xc_math::sqrt(Pi)) + C2008) - -0.99 / xc_math::pow(C1909, 2);
        const double C2010 =
            C1918 * 0.0042 * xc_math::pow(rhoA, C1886) * 2.64 * C2009 / (6. * C1908 * C1903);
        const double C2011 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2));
        const double C2012 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) / xc_math::pow(C1909, 2);
        const double C2013 =
            (C2011 / (0.66 * xc_math::sqrt(Pi)) + C2012) - -0.99 / xc_math::pow(C1909, 2);
        const double C2014 = C1925 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 * 2.64 * C2013;
        const double C2015 = (C2003 * 2.64 * C2006 / (6. * C1908) + C2010) -
                             C2014 / (6. * C1908 * xc_math::pow(C1903, 2));
        const double C2016 = xc_math::pow(rhoA, C1886) * (C1894 / 2. + 0.0042 * C1895 / C1903);
        const double C2017 = -2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) * 2 * C1909;
        const double C2018 = -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * 2 * C1909;
        const double C2019 = xc_math::sqrt(Pi) * C2017 / (0.287496 * xc_math::sqrt(Pi)) -
                             C2018 / xc_math::pow(C1909, 4);
        const double C2020 = 2.64 * (C2019 - (- -1.98 * C1909) / xc_math::pow(C1909, 4));
        const double C2021 = xc_math::pow(rhoA, C1886) * (C1894 / 2. + 0.0042 * C1895 / C1903);
        const double C2022 =
            1.7424 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910;
        const double C2023 =
            xc_math::pow(C1909, 2) * xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908;
        const double C2024 =
            (C2015 + C1930 * C2016 * C2020 / (6. * C1908)) + C1931 * C2021 * C2022 / C2023;
        const double C2025 = xc_math::pow(rhoA, C1886) * (C1894 / 2. + 0.0042 * C1895 / C1903);
        const double C2026 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2));
        const double C2027 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) / xc_math::pow(C1909, 2);
        const double C2028 =
            (C2026 / (0.66 * xc_math::sqrt(Pi)) + C2027) - -0.99 / xc_math::pow(C1909, 2);
        const double C2029 =
            (0.66 / C1909 - C1912) * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)));
        const double C2030 =
            (xc_math::sqrt(Pi) * xc_math::erf(C1909 / 0.66) + C2029) - 0.99 / C1909;
        const double C2031 = C1929 * (C2025 * 0.1584e2 * C2028 + 0. * (C2030 + C1912));
        const double C2033 =
            C1886 * xc_math::pow(rhoA, C1886 - 1) * (C1894 / 2. + 0.0042 * C1895 / C1903);
        const double C2034 = C2033 * 2.64 * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))));
        const double C2035 = xc_math::pow(rhoA, C1886) * 2.64 *
                             (1 - xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))));
        const double C2036 = C2034 / (6. * C1908) + C1918 * 0.0042 * C2035 / (6. * C1908 * C1903);
        const double C2037 = xc_math::pow(rhoA, C1886) * 0.0042 * C1895 * 2.64 *
                             (1 - xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))));
        const double C2038 = C2036 - C1925 * C2037 / (6. * C1908 * xc_math::pow(C1903, 2));
        const double C2039 = xc_math::pow(rhoA, C1886) * (C1894 / 2. + 0.0042 * C1895 / C1903);
        const double C2040 = 2.64 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910;
        const double C2041 =
            C1931 * C2039 * C2040 / (xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908);
        const double C2042 = xc_math::pow(rhoA, C1886) * (C1894 / 2. + 0.0042 * C1895 / C1903);
        const double C2043 =
            C2042 * 0.1584e2 * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))));
        const double C2044 =
            (0.66 / C1909 - C1912) * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)));
        const double C2045 =
            (xc_math::sqrt(Pi) * xc_math::erf(C1909 / 0.66) + C2044) - 0.99 / C1909;
        const double C2046 = C1929 * (C2043 + 0. * (C2045 + C1912)) / xc_math::pow(6. * C1908, 2);
        const double C2047 =
            C1886 * xc_math::pow(rhoA, C1886 - 1) * (C1894 / 2. + 0.0042 * C1895 / C1903);
        const double C2048 = (0.66 / C1909 - C1912) *
                             xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910;
        const double C2049 =
            C2047 * -2.64 * C2048 / (xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908);
        const double C2050 = (0.66 / C1909 - C1912) *
                             xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910;
        const double C2051 = xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908 * C1903;
        const double C2052 = C1918 * 0.0042 * xc_math::pow(rhoA, C1886) * -2.64 * C2050 / C2051;
        const double C2053 = (0.66 / C1909 - C1912) *
                             xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910;
        const double C2054 = C1925 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 * -2.64 * C2053;
        const double C2055 =
            xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908 * xc_math::pow(C1903, 2);
        const double C2056 = xc_math::pow(rhoA, C1886) * (C1894 / 2. + 0.0042 * C1895 / C1903);
        const double C2057 =
            1.7424 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910;
        const double C2058 =
            xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * xc_math::pow(C1909, 2) * 6. * C1908;
        const double C2059 = ((C2049 + C2052) - C2054 / C2055) + C1930 * C2056 * C2057 / C2058;
        const double C2060 = xc_math::pow(rhoA, C1886) * (C1894 / 2. + 0.0042 * C1895 / C1903);
        const double C2061 = 2.64 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910;
        const double C2062 =
            C1933 * C2060 * C2061 / (xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908);
        const double C2063 = xc_math::pow(rhoA, C1886) * (C1894 / 2. + 0.0042 * C1895 / C1903);
        const double C2064 =
            C1910 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910;
        const double C2065 = -8. * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) +
                             8. * C2064 / xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2066 = C1931 * C2063 * -2.64 * (0.66 / C1909 - C1912) * C2065;
        const double C2067 = xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908 * C2066;
        const double C2068 = xc_math::pow(rhoA, C1886) * (C1894 / 2. + 0.0042 * C1895 / C1903);
        const double C2069 = (0.66 / C1909 - C1912) *
                             xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910;
        const double C2070 = 16. * C1910 * 4. * xc_math::pow(C1910, 2) * 6. * C1908;
        const double C2071 = C2067 - C1931 * C2068 * -2.64 * C2069 * C2070;
        const double C2072 =
            C2071 / xc_math::pow(xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908, 2);
        const double C2073 = xc_math::pow(rhoA, C1886) * (C1894 / 2. + 0.0042 * C1895 / C1903);
        const double C2074 = (0.66 / C1909 - C1912) *
                             xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910;
        const double C2075 =
            C2073 * -0.1584e2 * C2074 / xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2076 =
            (0.66 / C1909 - C1912) * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)));
        const double C2077 =
            (xc_math::sqrt(Pi) * xc_math::erf(C1909 / 0.66) + C2076) - 0.99 / C1909;
        const double C2078 = C1929 * (C2075 + 0. * (C2077 + C1912)) / xc_math::pow(6. * C1908, 2);
        const double C2080 =
            (0.66 / C1909 - C1912) * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)));
        const double C2081 =
            (xc_math::sqrt(Pi) * xc_math::erf(C1909 / 0.66) + C2080) - 0.99 / C1909;
        const double C2082 =
            xc_math::pow(rhoA, C1886) * 0.0042 * C1895 * 0.1584e2 * (C2081 + C1912);
        const double C2083 = C1925 * C2082 / (xc_math::pow(6. * C1908, 2) * xc_math::pow(C1903, 2));
        const double C2084 =
            (0.66 / C1909 - C1912) * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)));
        const double C2085 =
            (xc_math::sqrt(Pi) * xc_math::erf(C1909 / 0.66) + C2084) - 0.99 / C1909;
        const double C2086 =
            C1918 * 0.0042 * xc_math::pow(rhoA, C1886) * 0.1584e2 * (C2085 + C1912);
        const double C2087 =
            C1886 * xc_math::pow(rhoA, C1886 - 1) * (C1894 / 2. + 0.0042 * C1895 / C1903);
        const double C2088 =
            (0.66 / C1909 - C1912) * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)));
        const double C2089 =
            (xc_math::sqrt(Pi) * xc_math::erf(C1909 / 0.66) + C2088) - 0.99 / C1909;
        const double C2090 = C2087 * 0.1584e2 * (C2089 + C1912) / xc_math::pow(6. * C1908, 2);
        const double C2091 = C2083 - (C2086 / (xc_math::pow(6. * C1908, 2) * C1903) + C2090);
        const double C2092 = xc_math::pow(rhoA, C1886) * (C1894 / 2. + 0.0042 * C1895 / C1903);
        const double C2093 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2));
        const double C2094 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) / xc_math::pow(C1909, 2);
        const double C2095 =
            (C2093 / (0.66 * xc_math::sqrt(Pi)) + C2094) - -0.99 / xc_math::pow(C1909, 2);
        const double C2096 = 6. * C1930 * C2092 * 2.64 * C2095 / xc_math::pow(6. * C1908, 2);
        const double C2097 = xc_math::pow(rhoA, C1886) * (C1894 / 2. + 0.0042 * C1895 / C1903);
        const double C2098 = C2097 * 2.64 * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))));
        const double C2099 = (C2091 - C2096) - 6. * C1933 * C2098 / xc_math::pow(6. * C1908, 2);
        const double C2100 = xc_math::pow(rhoA, C1886) * (C1894 / 2. + 0.0042 * C1895 / C1903);
        const double C2101 = (0.66 / C1909 - C1912) *
                             xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910;
        const double C2102 =
            C1931 * C2100 * -2.64 * C2101 * 6. * xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2103 =
            C2102 / xc_math::pow(xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908, 2);
        const double C2104 =
            (0.66 / C1909 - C1912) * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)));
        const double C2105 =
            (xc_math::sqrt(Pi) * xc_math::erf(C1909 / 0.66) + C2104) - 0.99 / C1909;
        const double C2106 = xc_math::pow(rhoA, C1886) * (C1894 / 2. + 0.0042 * C1895 / C1903);
        const double C2107 =
            (0.66 / C1909 - C1912) * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)));
        const double C2108 =
            (xc_math::sqrt(Pi) * xc_math::erf(C1909 / 0.66) + C2107) - 0.99 / C1909;
        const double C2109 = C1929 * C2106 * 0.1584e2 * (C2108 + C1912) * 72. * C1908;
        const double C2110 = xc_math::pow(6. * C1908, 2) * C1929 * 0. * (C2105 + C1912) - C2109;
        const double C2112 =
            (0.66 / C1909 - C1912) * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)));
        const double C2113 =
            (xc_math::sqrt(Pi) * xc_math::erf(C1909 / 0.66) + C2112) - 0.99 / C1909;
        const double C2114 =
            (1. - 2.64 * (C2113 + C1912) / (6. * C1908)) * 0.0042 * xc_math::pow(rhoA, C1886);
        const double C2115 =
            (0.66 / C1909 - C1912) * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)));
        const double C2116 =
            (xc_math::sqrt(Pi) * xc_math::erf(C1909 / 0.66) + C2115) - 0.99 / C1909;
        const double C2117 = (1. - 2.64 * (C2116 + C1912) / (6. * C1908)) * 0.0042 * C1886 *
                             xc_math::pow(rhoA, C1886 - 1);
        const double C2118 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2));
        const double C2119 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) / xc_math::pow(C1909, 2);
        const double C2120 =
            (C2118 / (0.66 * xc_math::sqrt(Pi)) + C2119) - -0.99 / xc_math::pow(C1909, 2);
        const double C2121 =
            C1930 * 2.64 * C2120 * 0.0042 * xc_math::pow(rhoA, C1886) / (C1903 * 6. * C1908);
        const double C2122 = (C1925 * C2114 / xc_math::pow(C1903, 2) - C2117 / C1903) + C2121;
        const double C2123 = (1 - xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)))) * 0.0042 *
                             xc_math::pow(rhoA, C1886);
        const double C2124 = C2122 + C1933 * 2.64 * C2123 / (C1903 * 6. * C1908);
        const double C2125 = (0.66 / C1909 - C1912) *
                             xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910;
        const double C2126 = C1903 * xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908;
        const double C2127 = C1931 * -2.64 * C2125 * 0.0042 * xc_math::pow(rhoA, C1886) / C2126;
        const double C2128 =
            (0.66 / C1909 - C1912) * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)));
        const double C2129 =
            (xc_math::sqrt(Pi) * xc_math::erf(C1909 / 0.66) + C2128) - 0.99 / C1909;
        const double C2130 =
            C1929 * 0.1584e2 * (C2129 + C1912) * 0.0042 * xc_math::pow(rhoA, C1886);
        const double C2131 = (C2124 + C2127) - C2130 / (C1903 * xc_math::pow(6. * C1908, 2));
        const double C2132 =
            (0.66 / C1909 - C1912) * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)));
        const double C2133 =
            (xc_math::sqrt(Pi) * xc_math::erf(C1909 / 0.66) + C2132) - 0.99 / C1909;
        const double C2134 = (1. - 2.64 * (C2133 + C1912) / (6. * C1908)) *
                             xc_math::pow(rhoA, C1886) * 0.0042 * C1895;
        const double C2135 = (-C1925 * C2134 * 2 * C1903) / xc_math::pow(C1903, 4);
        const double C2136 =
            (0.66 / C1909 - C1912) * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)));
        const double C2137 =
            (xc_math::sqrt(Pi) * xc_math::erf(C1909 / 0.66) + C2136) - 0.99 / C1909;
        const double C2138 = (1. - 2.64 * (C2137 + C1912) / (6. * C1908)) * C1886 *
                             xc_math::pow(rhoA, C1886 - 1) * 0.0042 * C1895;
        const double C2139 =
            (0.66 / C1909 - C1912) * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)));
        const double C2140 =
            (xc_math::sqrt(Pi) * xc_math::erf(C1909 / 0.66) + C2139) - 0.99 / C1909;
        const double C2141 =
            (1. - 2.64 * (C2140 + C1912) / (6. * C1908)) * 0.0042 * xc_math::pow(rhoA, C1886);
        const double C2142 =
            (-C2138) / xc_math::pow(C1903, 2) - C1918 * C2141 / xc_math::pow(C1903, 2);
        const double C2143 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2));
        const double C2144 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) / xc_math::pow(C1909, 2);
        const double C2145 =
            (C2143 / (0.66 * xc_math::sqrt(Pi)) + C2144) - -0.99 / xc_math::pow(C1909, 2);
        const double C2146 = C1930 * -2.64 * C2145 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895;
        const double C2147 = (C2135 - C2142) + C2146 / (xc_math::pow(C1903, 2) * 6. * C1908);
        const double C2148 = (1 - xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)))) *
                             xc_math::pow(rhoA, C1886) * 0.0042 * C1895;
        const double C2149 = C1933 * -2.64 * C2148 / (xc_math::pow(C1903, 2) * 6. * C1908);
        const double C2150 = (0.66 / C1909 - C1912) *
                             xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910;
        const double C2151 = C1931 * 2.64 * C2150 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895;
        const double C2152 =
            xc_math::pow(C1903, 2) * xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908;
        const double C2153 =
            (0.66 / C1909 - C1912) * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)));
        const double C2154 =
            (xc_math::sqrt(Pi) * xc_math::erf(C1909 / 0.66) + C2153) - 0.99 / C1909;
        const double C2155 =
            -0.1584e2 * (C2154 + C1912) * xc_math::pow(rhoA, C1886) * 0.0042 * C1895;
        const double C2156 = C1929 * C2155 / (xc_math::pow(C1903, 2) * xc_math::pow(6. * C1908, 2));
        const double C2158 =
            (0.66 / C1909 - C1912) * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)));
        const double C2159 =
            (xc_math::sqrt(Pi) * xc_math::erf(C1909 / 0.66) + C2158) - 0.99 / C1909;
        const double C2160 =
            (1. - 2.64 * (C2159 + C1912) / (6. * C1908)) * 0.0042 * xc_math::pow(rhoA, C1886);
        const double C2161 =
            (0.66 / C1909 - C1912) * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)));
        const double C2162 =
            (xc_math::sqrt(Pi) * xc_math::erf(C1909 / 0.66) + C2161) - 0.99 / C1909;
        const double C2163 =
            C2160 / C1903 + C1929 * 0. * (C2162 + C1912) / xc_math::pow(6. * C1908, 2);
        const double C2164 = xc_math::pow(rhoA, C1886) * (C1894 / 2. + 0.0042 * C1895 / C1903);
        const double C2165 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2));
        const double C2166 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) / xc_math::pow(C1909, 2);
        const double C2167 =
            (C2165 / (0.66 * xc_math::sqrt(Pi)) + C2166) - -0.99 / xc_math::pow(C1909, 2);
        const double C2168 =
            (0.66 / C1909 - C1912) * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)));
        const double C2169 =
            (xc_math::sqrt(Pi) * xc_math::erf(C1909 / 0.66) + C2168) - 0.99 / C1909;
        const double C2170 = C2164 * 2.64 * C2167 / (6. * C1908) -
                             C1929 * 0. * (C2169 + C1912) / xc_math::pow(6. * C1908, 2);
        const double C2171 = xc_math::pow(rhoA, C1886) * (C1894 / 2. + 0.0042 * C1895 / C1903);
        const double C2172 = C2171 * 2.64 * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))));
        const double C2173 =
            (0.66 / C1909 - C1912) * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)));
        const double C2174 =
            (xc_math::sqrt(Pi) * xc_math::erf(C1909 / 0.66) + C2173) - 0.99 / C1909;
        const double C2175 =
            C2172 / (6. * C1908) - C1929 * 0. * (C2174 + C1912) / xc_math::pow(6. * C1908, 2);
        const double C2177 = xc_math::pow(rhoA, C1886) * (C1894 / 2. + 0.0042 * C1895 / C1903);
        const double C2178 = (0.66 / C1909 - C1912) *
                             xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910;
        const double C2179 =
            C2177 * -2.64 * C2178 / (xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908);
        const double C2180 =
            (0.66 / C1909 - C1912) * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)));
        const double C2181 =
            (xc_math::sqrt(Pi) * xc_math::erf(C1909 / 0.66) + C2180) - 0.99 / C1909;
        const double C2182 = C2179 - C1929 * 0. * (C2181 + C1912) / xc_math::pow(6. * C1908, 2);
        const double C2183 =
            (0.66 / C1909 - C1912) * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)));
        const double C2184 =
            (xc_math::sqrt(Pi) * xc_math::erf(C1909 / 0.66) + C2183) - 0.99 / C1909;
        const double C2185 = xc_math::pow(rhoA, C1886) * (C1894 / 2. + 0.0042 * C1895 / C1903);
        const double C2186 =
            (0.66 / C1909 - C1912) * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)));
        const double C2187 =
            (xc_math::sqrt(Pi) * xc_math::erf(C1909 / 0.66) + C2186) - 0.99 / C1909;
        const double C2188 = C1929 * 0. * (C2184 + C1912) + C2185 * 0.1584e2 * (C2187 + C1912);
        const double C2228 = C1885 * (C1885 - 1) * (C1885 - 2) * xc_math::pow(C1884, C1885 - 3) *
                             xc_math::pow(C1914, 2) * C1914;
        const double C2229 = C1886 * (C1886 - 1) * (C1886 - 2) * xc_math::pow(C1884, C1886 - 3) *
                             xc_math::pow(C1914, 2) * C1914;
        const double C2230 =
            (C2191 *
                 (C1916 * xc_math::sqrt(sigmaAa + SigmaGuard) * 2 * C1891 +
                  C1916 * xc_math::sqrt(sigmaAa + SigmaGuard) * 2 * C1891) /
                 xc_math::pow(C1891, 4) +
             ((xc_math::pow(C1891, 4) * C1916 * 2 * C1916 * xc_math::sqrt(sigmaAa + SigmaGuard) -
               C1916 * C1916 * xc_math::sqrt(sigmaAa + SigmaGuard) * 2 * C1891 * 4 *
                   xc_math::pow(C1891, 3)) /
                  xc_math::pow(C1891, 8) -
              (-C1953 * xc_math::sqrt(sigmaAa + SigmaGuard) * 2 * C1891) / xc_math::pow(C1891, 4)) *
                 C1916) -
            C2229 * xc_math::sqrt(sigmaAa + SigmaGuard) / xc_math::pow(C1891, 2);
        const double C2231 = (4 * C1917 * C2192 + 2 * C1954 * C1917) + 2 * C1892 * C2230;
        const double C2232 = 0.0084 * C2231;
        const double C2233 = C2231;
        const double C2234 =
            ((C2230 + C2233 / (2 * xc_math::sqrt(C1897))) +
             ((-C1957 / xc_math::sqrt(C1897)) / xc_math::pow(2 * xc_math::sqrt(C1897), 2) -
              (-xc_math::pow(C1920, 2) *
               (4 * C1897 / xc_math::sqrt(C1897) +
                xc_math::pow(2 * xc_math::sqrt(C1897), 2) / (2 * xc_math::sqrt(C1897)))) /
                  xc_math::pow(xc_math::sqrt(C1897) * xc_math::pow(2 * xc_math::sqrt(C1897), 2),
                               2)) *
                 C1920) -
            C2195 * 2 * C1920 / (xc_math::sqrt(C1897) * xc_math::pow(2 * xc_math::sqrt(C1897), 2));
        const double C2235 =
            (C2234 / C1899 + ((-C1958) / xc_math::pow(C1899, 2) -
                              (-xc_math::pow(C1921, 2) * 2 * C1899) / xc_math::pow(C1899, 4)) *
                                 C1921) -
            C2196 * 2 * C1921 / xc_math::pow(C1899, 2);
        const double C2236 = C1888 * C2235;
        const double C2237 =
            ((((C2236 / C1891 + ((((C1923 * 2 * C1891 / xc_math::pow(C1891, 4) -
                                    (C1916 * C1901 * 2 * C1891 * 4 * xc_math::pow(C1891, 3) -
                                     xc_math::pow(C1891, 4) * 2 * C1916 * C1901) /
                                        xc_math::pow(C1891, 8)) *
                                       C1916 -
                                   C1960 / xc_math::pow(C1891, 2)) -
                                  (-C1953 * C1901 * 2 * C1891) / xc_math::pow(C1891, 4)) -
                                 (-C1923 * C1916 * 2 * C1891) / xc_math::pow(C1891, 4)) *
                                    C1916) +
               ((-C1916) / xc_math::pow(C1891, 2) - C1916 / xc_math::pow(C1891, 2)) * C2198) +
              ((((-C1923) / xc_math::pow(C1891, 2) -
                 (-C1916 * C1901 * 2 * C1891) / xc_math::pow(C1891, 4)) +
                C1916 * C1901 * 2 * C1891 / xc_math::pow(C1891, 4)) -
               C1923 / xc_math::pow(C1891, 2)) *
                  C2191) +
             (2 * C1891 * xc_math::pow(C1916, 2) / xc_math::pow(C1891, 4) -
              C1953 / xc_math::pow(C1891, 2)) *
                 C1923) -
            C2229 * C1901 / xc_math::pow(C1891, 2);
        const double C2238 = C2237;
        const double C2239 =
            ((((C2232 / C1903 + ((((C1919 * 2 * C1903 / xc_math::pow(C1903, 4) -
                                    (C1925 * C1896 * 2 * C1903 * 4 * xc_math::pow(C1903, 3) -
                                     xc_math::pow(C1903, 4) * 2 * C1925 * C1896) /
                                        xc_math::pow(C1903, 8)) *
                                       C1925 -
                                   C1956 / xc_math::pow(C1903, 2)) -
                                  (-C1962 * C1896 * 2 * C1903) / xc_math::pow(C1903, 4)) -
                                 (-C1919 * C1925 * 2 * C1903) / xc_math::pow(C1903, 4)) *
                                    C1925) +
               ((-C1925) / xc_math::pow(C1903, 2) - C1925 / xc_math::pow(C1903, 2)) * C2194) +
              ((((-C1919) / xc_math::pow(C1903, 2) -
                 (-C1925 * C1896 * 2 * C1903) / xc_math::pow(C1903, 4)) +
                C1925 * C1896 * 2 * C1903 / xc_math::pow(C1903, 4)) -
               C1919 / xc_math::pow(C1903, 2)) *
                  C2200) +
             (2 * C1903 * xc_math::pow(C1925, 2) / xc_math::pow(C1903, 4) -
              C1962 / xc_math::pow(C1903, 2)) *
                 C1919) -
            C2238 * C1896 / xc_math::pow(C1903, 2);
        const double C2240 = C2239;
        const double C2241 = (C2202 * (C1927 * C1883 * 2 * C1905 + C1927 * C1883 * 2 * C1905) /
                                  xc_math::pow(C1905, 4) +
                              ((xc_math::pow(C1905, 4) * C1927 * 2 * C1927 * C1883 -
                                C1927 * C1927 * C1883 * 2 * C1905 * 4 * xc_math::pow(C1905, 3)) /
                                   xc_math::pow(C1905, 8) -
                               (-C1964 * C1883 * 2 * C1905) / xc_math::pow(C1905, 4)) *
                                  C1927) -
                             C2240 * C1883 / xc_math::pow(C1905, 2);
        const double C2242 =
            ((((C2241 * C1890 / (2 * xc_math::sqrt(C1906)) +
                (C1965 / (2 * xc_math::sqrt(C1906)) -
                 xc_math::pow(C1928, 2) /
                     (xc_math::sqrt(C1906) * xc_math::pow(2 * xc_math::sqrt(C1906), 2))) *
                    C1915) +
               C2190 * C1928 / xc_math::sqrt(C1906)) +
              (C1915 / (2 * xc_math::sqrt(C1906)) +
               ((C1915 / (2 * xc_math::sqrt(C1906)) -
                 C1928 * C1890 /
                     (xc_math::sqrt(C1906) * xc_math::pow(2 * xc_math::sqrt(C1906), 2))) -
                C1928 * C1890 /
                    (xc_math::sqrt(C1906) * xc_math::pow(2 * xc_math::sqrt(C1906), 2)))) *
                  C2203) +
             ((((-C1915 / xc_math::sqrt(C1906)) / xc_math::pow(2 * xc_math::sqrt(C1906), 2) -
                (-C1928 * C1890 *
                 (4 * C1906 / xc_math::sqrt(C1906) +
                  xc_math::pow(2 * xc_math::sqrt(C1906), 2) / (2 * xc_math::sqrt(C1906)))) /
                    xc_math::pow(xc_math::sqrt(C1906) * xc_math::pow(2 * xc_math::sqrt(C1906), 2),
                                 2)) *
                   C1928 -
               (C1965 * C1890 + C1915 * C1928) /
                   (xc_math::sqrt(C1906) * xc_math::pow(2 * xc_math::sqrt(C1906), 2))) +
              C1952 / (2 * xc_math::sqrt(C1906))) *
                 C1928) +
            xc_math::sqrt(C1906) * C2228;
        const double C2243 = 2. * C2242;
        const double C2244 =
            (-0.33 * C2243 / xc_math::pow(C1909, 2) +
             ((- -0.33 * C1967 * 2 * C1909) / xc_math::pow(C1909, 4) -
              (xc_math::pow(C1909, 4) * -0.66 * xc_math::pow(C1930, 2) -
               C1930 * -0.33 * C1930 * 2 * C1909 * 4 * xc_math::pow(C1909, 3)) /
                  xc_math::pow(C1909, 8)) *
                 C1930) -
            C2205 * (C1930 * -0.66 * C1909 - 0.33 * C1930 * 2 * C1909) / xc_math::pow(C1909, 4);
        const double C2245 = ((6 * xc_math::pow(C1931, 2) + 6 * C1910 * C1968) * C1931 +
                              6 * C1910 * 2 * C1931 * C2206) +
                             3 * xc_math::pow(C1910, 2) * C2244;
        const double C2246 = 4. * C2245;
        const double C2247 = (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) /
                                  xc_math::pow(C1909, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * C1933) -
                             C1931 * (0.66 / C1909 - C1912) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2248 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C1909, 2)) *
                                 C1930 +
                             C2247;
        const double C2249 = ((((1. - 2.64 * (C1972 + C1912) / (6. * C1908)) * C1886 * (C1886 - 1) *
                                    xc_math::pow(rhoA, C1886 - 2) * 0.0042 * C1895 +
                                C2248 * -2.64 * C1886 * xc_math::pow(rhoA, C1886 - 1) * 0.0042 *
                                    C1895 / (6. * C1908)) +
                               C1933 * -2.64 * C1886 * xc_math::pow(rhoA, C1886 - 1) * 0.0042 *
                                   C1895 / (6. * C1908)) +
                              C1929 * C1886 * xc_math::pow(rhoA, C1886 - 1) * 0.0042 * C1895 *
                                  0.1584e2 * (C1972 + C1912) / xc_math::pow(6. * C1908, 2)) +
                             (1. - 2.64 * (C1972 + C1912) / (6. * C1908)) * 0.0042 * C1886 *
                                 xc_math::pow(rhoA, C1886 - 1) * C1918;
        const double C2250 = (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) /
                                  xc_math::pow(C1909, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * C1933) -
                             C1931 * (0.66 / C1909 - C1912) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2251 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C1909, 2)) *
                                 C1930 +
                             C2250;
        const double C2252 =
            (((1. - 2.64 * (C1975 + C1912) / (6. * C1908)) * 0.0042 * C1886 * (C1886 - 1) *
                  xc_math::pow(rhoA, C1886 - 2) +
              C2251 * -0.011088 * C1886 * xc_math::pow(rhoA, C1886 - 1) / (6. * C1908)) +
             C1933 * -0.011088 * C1886 * xc_math::pow(rhoA, C1886 - 1) / (6. * C1908)) +
            C1929 * 0.0042 * C1886 * xc_math::pow(rhoA, C1886 - 1) * 0.1584e2 * (C1975 + C1912) /
                xc_math::pow(6. * C1908, 2);
        const double C2253 =
            (C1886 * (C1886 - 1) * (C1886 - 2) * xc_math::pow(rhoA, C1886 - 3) *
                 (C1894 / 2. + 0.0042 * C1895 / C1903) +
             C1918 * 0.0042 * C1886 * (C1886 - 1) * xc_math::pow(rhoA, C1886 - 2) / C1903) -
            C1925 * C1886 * (C1886 - 1) * xc_math::pow(rhoA, C1886 - 2) * 0.0042 * C1895 /
                xc_math::pow(C1903, 2);
        const double C2254 = (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) /
                                  xc_math::pow(C1909, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * C1933) -
                             C1931 * (0.66 / C1909 - C1912) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2255 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C1909, 2)) *
                                 C1930 +
                             C2254;
        const double C2256 =
            (((1. - 2.64 * (C1979 + C1912) / (6. * C1908)) * C2253 +
              C2255 * -2.64 * C1977 / (6. * C1908)) +
             C1933 * -2.64 * C1977 / (6. * C1908)) +
            C1929 * C1977 * 0.1584e2 * (C1979 + C1912) / xc_math::pow(6. * C1908, 2);
        const double C2257 = ((((C2200 * C1973 + C2249 * C1925) / xc_math::pow(C1903, 2) +
                                ((-C1925 * C1973 * 2 * C1903) / xc_math::pow(C1903, 4) -
                                 (-C1918 * C1976) / xc_math::pow(C1903, 2)) *
                                    C1925) -
                               C2193 * C1976 / C1903) -
                              C2252 * C1918 / C1903) -
                             C2256;
        const double C2258 =
            (C1886 * (C1886 - 1) * xc_math::pow(rhoA, C1886 - 2) *
                 (C1894 / 2. + 0.0042 * C1895 / C1903) +
             C1918 * 0.0042 * C1886 * xc_math::pow(rhoA, C1886 - 1) / C1903) -
            C1925 * C1886 * xc_math::pow(rhoA, C1886 - 1) * 0.0042 * C1895 / xc_math::pow(C1903, 2);
        const double C2259 = C1930 * xc_math::sqrt(Pi) * -2 *
                             xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) * 2 * C1909 / 0.4356;
        const double C2260 =
            C1931 * 0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                (xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * xc_math::pow(C1909, 2)) -
            C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * 2 * C1909 /
                xc_math::pow(C1909, 4);
        const double C2261 = (C2259 / (0.66 * xc_math::sqrt(Pi)) + C2260) +
                             C1930 * -1.98 * C1909 / xc_math::pow(C1909, 4);
        const double C2262 =
            (((C2257 + C2205 * C1982 * 2.64 * C1985 / (6. * C1908)) +
              C2258 * C1930 * 2.64 * C1985 / (6. * C1908)) +
             C2261 * C1930 * 2.64 * C1982 / (6. * C1908)) -
            C1929 * 6. * C1930 * C1982 * 2.64 * C1985 / xc_math::pow(6. * C1908, 2);
        const double C2263 =
            (C1886 * (C1886 - 1) * xc_math::pow(rhoA, C1886 - 2) *
                 (C1894 / 2. + 0.0042 * C1895 / C1903) +
             C1918 * 0.0042 * C1886 * xc_math::pow(rhoA, C1886 - 1) / C1903) -
            C1925 * C1886 * xc_math::pow(rhoA, C1886 - 1) * 0.0042 * C1895 / xc_math::pow(C1903, 2);
        const double C2264 =
            2.64 * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)))) * C2263 +
            C1931 * C1987 * 2.64 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2265 =
            (C1886 * (C1886 - 1) * xc_math::pow(rhoA, C1886 - 2) *
                 (C1894 / 2. + 0.0042 * C1895 / C1903) +
             C1918 * 0.0042 * C1886 * xc_math::pow(rhoA, C1886 - 1) / C1903) -
            C1925 * C1886 * xc_math::pow(rhoA, C1886 - 1) * 0.0042 * C1895 / xc_math::pow(C1903, 2);
        const double C2266 =
            (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                 xc_math::pow(C1909, 2) -
             xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 * C1933) +
            (0.66 / C1909 - C1912) *
                (-8. * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) +
                 8. * C1910 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                     xc_math::pow(4. * xc_math::pow(C1910, 2), 2)) *
                C1931;
        const double C2267 =
            (((C2206 * C1989 * -2.64 * C1990 + C2265 * C1931 * -2.64 * C1990) +
              C2266 * C1931 * -2.64 * C1989) /
                 (xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908) -
             C1931 * C1931 * C1989 * -2.64 * C1990 * 16. * C1910 * 4. * xc_math::pow(C1910, 2) *
                 6. * C1908 /
                 xc_math::pow(xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908, 2)) -
            C1929 * C1931 * C1989 * -2.64 * C1990 * 6. *
                xc_math::pow(4. * xc_math::pow(C1910, 2), 2) /
                xc_math::pow(xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908, 2);
        const double C2268 =
            (C1886 * (C1886 - 1) * xc_math::pow(rhoA, C1886 - 2) *
                 (C1894 / 2. + 0.0042 * C1895 / C1903) +
             C1918 * 0.0042 * C1886 * xc_math::pow(rhoA, C1886 - 1) / C1903) -
            C1925 * C1886 * xc_math::pow(rhoA, C1886 - 1) * 0.0042 * C1895 / xc_math::pow(C1903, 2);
        const double C2269 = (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) /
                                  xc_math::pow(C1909, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * C1933) -
                             C1931 * (0.66 / C1909 - C1912) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2270 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C1909, 2)) *
                                 C1930 +
                             C2269;
        const double C2271 =
            ((((C1929 * 0. * (C1994 + C1912) +
                C2204 * (C1929 * 0. * (C1994 + C1912) + C1992 * 0.1584e2 * (C1994 + C1912))) +
               C2268 * C1929 * 0.1584e2 * (C1994 + C1912)) +
              C2270 * C1929 * (0.1584e2 * C1992 + 0. * (C1994 + C1912))) +
             C1933 * C1929 * (0.1584e2 * C1992 + 0. * (C1994 + C1912))) /
                xc_math::pow(6. * C1908, 2) +
            C1929 *
                (xc_math::pow(6. * C1908, 2) * C1929 * 0. * (C1994 + C1912) -
                 C1929 * C1992 * 0.1584e2 * (C1994 + C1912) * 72. * C1908) /
                xc_math::pow(6. * C1908, 4);
        const double C2272 = (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) /
                                  xc_math::pow(C1909, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * C1933) -
                             C1931 * (0.66 / C1909 - C1912) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2273 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C1909, 2)) *
                                 C1930 +
                             C2272;
        const double C2274 =
            ((((1. - 2.64 * (C1997 + C1912) / (6. * C1908)) * C1886 *
                   xc_math::pow(rhoA, C1886 - 1) * 0.0042 * C1895 +
               C2273 * -2.64 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 / (6. * C1908)) +
              C1933 * -2.64 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 / (6. * C1908)) +
             C1929 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 * 0.1584e2 * (C1997 + C1912) /
                 xc_math::pow(6. * C1908, 2)) +
            (1. - 2.64 * (C1997 + C1912) / (6. * C1908)) * 0.0042 * xc_math::pow(rhoA, C1886) *
                C1918;
        const double C2275 = (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) /
                                  xc_math::pow(C1909, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * C1933) -
                             C1931 * (0.66 / C1909 - C1912) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2276 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C1909, 2)) *
                                 C1930 +
                             C2275;
        const double C2277 =
            ((((((1 / xc_math::pow(C1903, 2) - 0. * (C2000 + C1912) / xc_math::pow(6. * C1908, 2)) *
                     C2274 -
                 0. * (C2000 + C1912) / xc_math::pow(6. * C1908, 2)) +
                ((-C1998 * 2 * C1903) / xc_math::pow(C1903, 4) -
                 0. * (C2000 + C1912) / xc_math::pow(6. * C1908, 2)) *
                    C1925) -
               C2204 * 0. * (C2000 + C1912) / xc_math::pow(6. * C1908, 2)) -
              C2276 * 0. * (C2000 + C1912) / xc_math::pow(6. * C1908, 2)) -
             C1933 * 0. * (C2000 + C1912) / xc_math::pow(6. * C1908, 2)) -
            C1929 *
                (xc_math::pow(6. * C1908, 2) * 0. * (C2000 + C1912) -
                 C1929 * 0. * (C2000 + C1912) * 72. * C1908) /
                xc_math::pow(6. * C1908, 4);
        const double C2278 =
            ((((((C2262 + C2208 * C1988 / (6. * C1908)) + C2264 * C1933 / (6. * C1908)) -
                C1929 * 6. * C1933 * C1988 / xc_math::pow(6. * C1908, 2)) +
               C2267) -
              C2271) +
             C1962 * C2277) +
            C2001 * C2238;
        const double C2279 =
            (C1886 * (C1886 - 1) * xc_math::pow(rhoA, C1886 - 2) *
                 (C1894 / 2. + 0.0042 * C1895 / C1903) +
             C1918 * 0.0042 * C1886 * xc_math::pow(rhoA, C1886 - 1) / C1903) -
            C1925 * C1886 * xc_math::pow(rhoA, C1886 - 1) * 0.0042 * C1895 / xc_math::pow(C1903, 2);
        const double C2280 = C1930 * xc_math::sqrt(Pi) * -2 *
                             xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) * 2 * C1909 / 0.4356;
        const double C2281 =
            C1931 * 0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                (xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * xc_math::pow(C1909, 2)) -
            C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * 2 * C1909 /
                xc_math::pow(C1909, 4);
        const double C2282 = (C2280 / (0.66 * xc_math::sqrt(Pi)) + C2281) +
                             C1930 * -1.98 * C1909 / xc_math::pow(C1909, 4);
        const double C2283 = C1930 * xc_math::sqrt(Pi) * -2 *
                             xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) * 2 * C1909 / 0.4356;
        const double C2284 =
            C1931 * 0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                (xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * xc_math::pow(C1909, 2)) -
            C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * 2 * C1909 /
                xc_math::pow(C1909, 4);
        const double C2285 = (C2283 / (0.66 * xc_math::sqrt(Pi)) + C2284) +
                             C1930 * -1.98 * C1909 / xc_math::pow(C1909, 4);
        const double C2286 =
            (((C1918 * 0.0042 * C1886 * xc_math::pow(rhoA, C1886 - 1) * 2.64 * C2009 +
               C2193 * 0.0042 * xc_math::pow(rhoA, C1886) * 2.64 * C2009) +
              C2285 * C1918 * 0.011088 * xc_math::pow(rhoA, C1886)) /
                 (6. * C1908 * C1903) -
             C1929 * C1918 * 0.0042 * xc_math::pow(rhoA, C1886) * 2.64 * C2009 * 6. * C1903 /
                 xc_math::pow(6. * C1908 * C1903, 2)) -
            C1925 * C1918 * 0.0042 * xc_math::pow(rhoA, C1886) * 2.64 * C2009 * 6. * C1908 /
                xc_math::pow(6. * C1908 * C1903, 2);
        const double C2287 = C1930 * xc_math::sqrt(Pi) * -2 *
                             xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) * 2 * C1909 / 0.4356;
        const double C2288 =
            C1931 * 0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                (xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * xc_math::pow(C1909, 2)) -
            C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * 2 * C1909 /
                xc_math::pow(C1909, 4);
        const double C2289 = (C2287 / (0.66 * xc_math::sqrt(Pi)) + C2288) +
                             C1930 * -1.98 * C1909 / xc_math::pow(C1909, 4);
        const double C2290 =
            ((C1925 * C1886 * xc_math::pow(rhoA, C1886 - 1) * 0.0042 * C1895 * 2.64 * C2013 +
              xc_math::pow(rhoA, C1886) * 0.0042 * C1895 * 2.64 * C2013 * C2200) +
             C1925 * 0.0042 * xc_math::pow(rhoA, C1886) * 2.64 * C2013 * C1918) +
            C1925 * 2.64 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 * C2289;
        const double C2291 = ((((C2279 * 2.64 * C2006 + C2282 * 2.64 * C2003) / (6. * C1908) +
                                ((-6. * C2003 * 2.64 * C2006) / xc_math::pow(6. * C1908, 2) -
                                 (-C2014 * 6. * xc_math::pow(C1903, 2)) /
                                     xc_math::pow(6. * C1908 * xc_math::pow(C1903, 2), 2)) *
                                    C1929) +
                               C2286) -
                              C2290 / (6. * C1908 * xc_math::pow(C1903, 2))) +
                             C1925 * C2014 * 6. * C1908 * 2 * C1903 /
                                 xc_math::pow(6. * C1908 * xc_math::pow(C1903, 2), 2);
        const double C2292 =
            (C1886 * xc_math::pow(rhoA, C1886 - 1) * (C1894 / 2. + 0.0042 * C1895 / C1903) +
             C1918 * 0.0042 * xc_math::pow(rhoA, C1886) / C1903) -
            C1925 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 / xc_math::pow(C1903, 2);
        const double C2293 =
            -2 *
            (2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) -
             2 * C1909 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) * 2 * C1909 / 0.4356) *
            C1930;
        const double C2294 = C1931 * 1.32 * C1909 *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2) -
                             1.32 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * C1930;
        const double C2295 = (C2293 * xc_math::sqrt(Pi) / (0.287496 * xc_math::sqrt(Pi)) -
                              C2294 / xc_math::pow(C1909, 4)) +
                             C1930 * C2018 * 4 * xc_math::pow(C1909, 3) / xc_math::pow(C1909, 8);
        const double C2296 = 2.64 * C2295 + C1930 * -2.64 *
                                                (1.98 * xc_math::pow(C1909, 4) -
                                                 1.98 * C1909 * 4 * xc_math::pow(C1909, 3)) /
                                                xc_math::pow(C1909, 8);
        const double C2297 =
            (C1886 * xc_math::pow(rhoA, C1886 - 1) * (C1894 / 2. + 0.0042 * C1895 / C1903) +
             C1918 * 0.0042 * xc_math::pow(rhoA, C1886) / C1903) -
            C1925 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 / xc_math::pow(C1903, 2);
        const double C2298 = 1.7424 *
                             (-8. * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) +
                              8. * C1910 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. *
                                  C1910 / xc_math::pow(4. * xc_math::pow(C1910, 2), 2)) *
                             C1931;
        const double C2299 =
            (2 * C1909 * xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908 * C1930 +
             xc_math::pow(C1909, 2) * 16. * C1910 * 4. * xc_math::pow(C1910, 2) * 6. * C1908 *
                 C1931) +
            xc_math::pow(C1909, 2) * 6. * xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * C1929;
        const double C2300 = (((((((C2291 + C2205 * C2016 * C2020 / (6. * C1908)) +
                                   C2292 * C1930 * C2020 / (6. * C1908)) +
                                  C2296 * C1930 * C2016 / (6. * C1908)) -
                                 C1929 * 6. * C1930 * C2016 * C2020 / xc_math::pow(6. * C1908, 2)) +
                                C2206 * C2021 * C2022 / C2023) +
                               C2297 * C1931 * C2022 / C2023) +
                              C2298 * C1931 * C2021 / C2023) -
                             C2299 * C1931 * C2021 * C2022 / xc_math::pow(C2023, 2);
        const double C2301 =
            (C1886 * xc_math::pow(rhoA, C1886 - 1) * (C1894 / 2. + 0.0042 * C1895 / C1903) +
             C1918 * 0.0042 * xc_math::pow(rhoA, C1886) / C1903) -
            C1925 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 / xc_math::pow(C1903, 2);
        const double C2302 = C1930 * xc_math::sqrt(Pi) * -2 *
                             xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) * 2 * C1909 / 0.4356;
        const double C2303 =
            C1931 * 0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                (xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * xc_math::pow(C1909, 2)) -
            C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * 2 * C1909 /
                xc_math::pow(C1909, 4);
        const double C2304 = (C2302 / (0.66 * xc_math::sqrt(Pi)) + C2303) +
                             C1930 * -1.98 * C1909 / xc_math::pow(C1909, 4);
        const double C2305 = (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) /
                                  xc_math::pow(C1909, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * C1933) -
                             C1931 * (0.66 / C1909 - C1912) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2306 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C1909, 2)) *
                                 C1930 +
                             C2305;
        const double C2307 =
            ((((C1929 * 0. * C2028 +
                (C1929 * 0. * C2028 + (C2025 * 0.1584e2 * C2028 + 0. * (C2030 + C1912))) * C2204) +
               C1929 * 0.1584e2 * C2028 * C2301) +
              C1929 * (0.1584e2 * C2025 + 0. * C2028) * C2304) +
             C1929 * 0. * C2028 * C2306) +
            C1929 * 0. * C2028 * C1933;
        const double C2308 =
            (((C2278 + C1930 * C2300) - C2307 * C1930 / xc_math::pow(6. * C1908, 2)) +
             C1929 * C1930 * C2031 * 72. * C1908 / xc_math::pow(6. * C1908, 4)) +
            (C2024 - C2031 / xc_math::pow(6. * C1908, 2)) * C2205;
        const double C2309 =
            (C1886 * (C1886 - 1) * xc_math::pow(rhoA, C1886 - 2) *
                 (C1894 / 2. + 0.0042 * C1895 / C1903) +
             C1918 * 0.0042 * C1886 * xc_math::pow(rhoA, C1886 - 1) / C1903) -
            C1925 * C1886 * xc_math::pow(rhoA, C1886 - 1) * 0.0042 * C1895 / xc_math::pow(C1903, 2);
        const double C2310 =
            2.64 * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)))) * C2309 +
            C1931 * C2033 * 2.64 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2311 = C1886 * xc_math::pow(rhoA, C1886 - 1) * 2.64 *
                                 (1 - xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)))) +
                             C1931 * xc_math::pow(rhoA, C1886) * 2.64 *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2312 =
            (((C2310 / (6. * C1908) +
               ((-C1918 * 0.0042 * C2035 * 6. * C1903) / xc_math::pow(6. * C1908 * C1903, 2) -
                6. * C2034 / xc_math::pow(6. * C1908, 2)) *
                   C1929) +
              C2193 * 0.0042 * C2035 / (6. * C1908 * C1903)) +
             C2311 * 0.0042 * C1918 / (6. * C1908 * C1903)) -
            C1925 * C1918 * 0.0042 * C2035 * 6. * C1908 / xc_math::pow(6. * C1908 * C1903, 2);
        const double C2313 = (C1886 * xc_math::pow(rhoA, C1886 - 1) * 0.0042 * C1895 * 2.64 *
                                  (1 - xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)))) +
                              0.0042 * xc_math::pow(rhoA, C1886) * 2.64 *
                                  (1 - xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)))) * C1918) +
                             C1931 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 * 2.64 *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2314 = (((C2312 - C2200 * C2037 / (6. * C1908 * xc_math::pow(C1903, 2))) -
                               C2313 * C1925 / (6. * C1908 * xc_math::pow(C1903, 2))) +
                              C1929 * C1925 * C2037 * 6. * xc_math::pow(C1903, 2) /
                                  xc_math::pow(6. * C1908 * xc_math::pow(C1903, 2), 2)) +
                             C1925 * C1925 * C2037 * 6. * C1908 * 2 * C1903 /
                                 xc_math::pow(6. * C1908 * xc_math::pow(C1903, 2), 2);
        const double C2315 =
            (C1886 * xc_math::pow(rhoA, C1886 - 1) * (C1894 / 2. + 0.0042 * C1895 / C1903) +
             C1918 * 0.0042 * xc_math::pow(rhoA, C1886) / C1903) -
            C1925 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 / xc_math::pow(C1903, 2);
        const double C2316 = 2.64 *
                             (-8. * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) +
                              8. * C1910 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. *
                                  C1910 / xc_math::pow(4. * xc_math::pow(C1910, 2), 2)) *
                             C1931;
        const double C2317 =
            (((C2206 * C2039 * C2040 + C2315 * C1931 * C2040) + C2316 * C1931 * C2039) /
                 (xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908) -
             C1931 * C1931 * C2039 * C2040 * 16. * C1910 * 4. * xc_math::pow(C1910, 2) * 6. *
                 C1908 /
                 xc_math::pow(xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908, 2)) -
            C1929 * C1931 * C2039 * C2040 * 6. * xc_math::pow(4. * xc_math::pow(C1910, 2), 2) /
                xc_math::pow(xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908, 2);
        const double C2318 =
            (C1886 * xc_math::pow(rhoA, C1886 - 1) * (C1894 / 2. + 0.0042 * C1895 / C1903) +
             C1918 * 0.0042 * xc_math::pow(rhoA, C1886) / C1903) -
            C1925 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 / xc_math::pow(C1903, 2);
        const double C2319 =
            (0. * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)))) +
             0.1584e2 * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)))) * C2318) +
            (C2042 * 0.1584e2 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2) +
             0. * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))))) *
                C1931;
        const double C2322 =
            (C2204 * (C2043 + 0. * (C2045 + C1912)) + C2319 * C1929) / xc_math::pow(6. * C1908, 2) -
            C1929 * C1929 * (C2043 + 0. * (C2045 + C1912)) * 72. * C1908 /
                xc_math::pow(6. * C1908, 4);
        const double C2323 =
            (C1886 * (C1886 - 1) * xc_math::pow(rhoA, C1886 - 2) *
                 (C1894 / 2. + 0.0042 * C1895 / C1903) +
             C1918 * 0.0042 * C1886 * xc_math::pow(rhoA, C1886 - 1) / C1903) -
            C1925 * C1886 * xc_math::pow(rhoA, C1886 - 1) * 0.0042 * C1895 / xc_math::pow(C1903, 2);
        const double C2324 =
            (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                 xc_math::pow(C1909, 2) -
             xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 * C1933) +
            (0.66 / C1909 - C1912) *
                (-8. * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) +
                 8. * C1910 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                     xc_math::pow(4. * xc_math::pow(C1910, 2), 2)) *
                C1931;
        const double C2325 =
            ((C2323 * -2.64 * C2048 + C2324 * -2.64 * C2047) /
                 (xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908) -
             C1931 * C2047 * -2.64 * C2048 * 16. * C1910 * 4. * xc_math::pow(C1910, 2) * 6. *
                 C1908 /
                 xc_math::pow(xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908, 2)) -
            C1929 * C2047 * -2.64 * C2048 * 6. * xc_math::pow(4. * xc_math::pow(C1910, 2), 2) /
                xc_math::pow(xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908, 2);
        const double C2326 =
            (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                 xc_math::pow(C1909, 2) -
             xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 * C1933) +
            (0.66 / C1909 - C1912) *
                (-8. * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) +
                 8. * C1910 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                     xc_math::pow(4. * xc_math::pow(C1910, 2), 2)) *
                C1931;
        const double C2327 =
            (16. * C1910 * 4. * xc_math::pow(C1910, 2) * 6. * C1908 * C1903 * C1931 +
             6. * xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * C1903 * C1929) +
            xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908 * C1925;
        const double C2328 =
            ((C1918 * 0.0042 * C1886 * xc_math::pow(rhoA, C1886 - 1) * -2.64 * C2050 +
              C2193 * 0.0042 * xc_math::pow(rhoA, C1886) * -2.64 * C2050) +
             C2326 * C1918 * -0.011088 * xc_math::pow(rhoA, C1886)) /
                C2051 -
            C2327 * C1918 * 0.0042 * xc_math::pow(rhoA, C1886) * -2.64 * C2050 /
                xc_math::pow(C2051, 2);
        const double C2329 =
            (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                 xc_math::pow(C1909, 2) -
             xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 * C1933) +
            (0.66 / C1909 - C1912) *
                (-8. * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) +
                 8. * C1910 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                     xc_math::pow(4. * xc_math::pow(C1910, 2), 2)) *
                C1931;
        const double C2330 =
            ((C1925 * C1886 * xc_math::pow(rhoA, C1886 - 1) * 0.0042 * C1895 * -2.64 * C2053 +
              xc_math::pow(rhoA, C1886) * 0.0042 * C1895 * -2.64 * C2053 * C2200) +
             C1925 * 0.0042 * xc_math::pow(rhoA, C1886) * -2.64 * C2053 * C1918) +
            C1925 * -2.64 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 * C2329;
        const double C2331 =
            (16. * C1910 * 4. * xc_math::pow(C1910, 2) * 6. * C1908 * xc_math::pow(C1903, 2) *
                 C1931 +
             6. * xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * xc_math::pow(C1903, 2) * C1929) +
            xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908 * 2 * C1903 * C1925;
        const double C2332 =
            (C1886 * xc_math::pow(rhoA, C1886 - 1) * (C1894 / 2. + 0.0042 * C1895 / C1903) +
             C1918 * 0.0042 * xc_math::pow(rhoA, C1886) / C1903) -
            C1925 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 / xc_math::pow(C1903, 2);
        const double C2333 = 1.7424 *
                             (-8. * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) +
                              8. * C1910 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. *
                                  C1910 / xc_math::pow(4. * xc_math::pow(C1910, 2), 2)) *
                             C1931;
        const double C2334 =
            (16. * C1910 * 4. * xc_math::pow(C1910, 2) * xc_math::pow(C1909, 2) * 6. * C1908 *
                 C1931 +
             xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 2 * C1909 * 6. * C1908 * C1930) +
            6. * xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * xc_math::pow(C1909, 2) * C1929;
        const double C2335 =
            ((((((C2325 + C2328) - C2330 / C2055) + C2331 * C2054 / xc_math::pow(C2055, 2)) +
               C2205 * C2056 * C2057 / C2058) +
              C2332 * C1930 * C2057 / C2058) +
             C2333 * C1930 * C2056 / C2058) -
            C2334 * C1930 * C2056 * C2057 / xc_math::pow(C2058, 2);
        const double C2336 =
            (C1886 * xc_math::pow(rhoA, C1886 - 1) * (C1894 / 2. + 0.0042 * C1895 / C1903) +
             C1918 * 0.0042 * xc_math::pow(rhoA, C1886) / C1903) -
            C1925 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 / xc_math::pow(C1903, 2);
        const double C2337 = 2.64 *
                             (-8. * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) +
                              8. * C1910 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. *
                                  C1910 / xc_math::pow(4. * xc_math::pow(C1910, 2), 2)) *
                             C1931;
        const double C2338 =
            (((C2208 * C2060 * C2061 + C2336 * C1933 * C2061) + C2337 * C1933 * C2060) /
                 (xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908) -
             C1931 * C1933 * C2060 * C2061 * 16. * C1910 * 4. * xc_math::pow(C1910, 2) * 6. *
                 C1908 /
                 xc_math::pow(xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908, 2)) -
            C1929 * C1933 * C2060 * C2061 * 6. * xc_math::pow(4. * xc_math::pow(C1910, 2), 2) /
                xc_math::pow(xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908, 2);
        const double C2339 =
            (C1886 * xc_math::pow(rhoA, C1886 - 1) * (C1894 / 2. + 0.0042 * C1895 / C1903) +
             C1918 * 0.0042 * xc_math::pow(rhoA, C1886) / C1903) -
            C1925 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 / xc_math::pow(C1903, 2);
        const double C2340 =
            (C1910 * (-8. * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) +
                      8. * C1910 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                          xc_math::pow(4. * xc_math::pow(C1910, 2), 2)) +
             xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910) *
            C1931;
        const double C2341 = (8. * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                  xc_math::pow(4. * xc_math::pow(C1910, 2), 2) -
                              8. * C2064 * 16. * C1910 * 4. * xc_math::pow(C1910, 2) /
                                  xc_math::pow(4. * xc_math::pow(C1910, 2), 4)) *
                                 C1931 +
                             8. * C2340 / xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2342 = (((C2063 * -2.64 * (0.66 / C1909 - C1912) * C2065 * C2206 +
                                C1931 * -2.64 * (0.66 / C1909 - C1912) * C2065 * C2339) +
                               C1930 * C1931 * C2063 * 1.7424 * C2065 / xc_math::pow(C1909, 2)) +
                              C1931 * C2063 * 2.64 * C2065 * C1933) +
                             C1931 * C2063 * -2.64 * (0.66 / C1909 - C1912) * C2341;
        const double C2343 =
            (16. * C1910 * 4. * xc_math::pow(C1910, 2) * 6. * C1908 * C2066 * C1931 +
             6. * xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * C2066 * C1929) +
            xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908 * C2342;
        const double C2344 =
            (C1886 * xc_math::pow(rhoA, C1886 - 1) * (C1894 / 2. + 0.0042 * C1895 / C1903) +
             C1918 * 0.0042 * xc_math::pow(rhoA, C1886) / C1903) -
            C1925 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 / xc_math::pow(C1903, 2);
        const double C2345 =
            (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                 xc_math::pow(C1909, 2) -
             xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 * C1933) +
            (0.66 / C1909 - C1912) *
                (-8. * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) +
                 8. * C1910 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                     xc_math::pow(4. * xc_math::pow(C1910, 2), 2)) *
                C1931;
        const double C2346 = 192. * xc_math::pow(C1910, 2) * 6. * C1908 * C1931 +
                             96. * C1910 * 4. * xc_math::pow(C1910, 2) * C1929;
        const double C2347 = (((C2343 - C2068 * -2.64 * C2069 * C2070 * C2206) -
                               C1931 * -2.64 * C2069 * C2070 * C2344) -
                              C1931 * -2.64 * C2068 * C2070 * C2345) -
                             C1931 * C2068 * -2.64 * C2069 * C2346;
        const double C2348 =
            (C2347 / xc_math::pow(xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908, 2) -
             C1931 * C2071 * 32. * C1910 * 4. * xc_math::pow(C1910, 2) * 6. * C1908 *
                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908 /
                 xc_math::pow(xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908, 4)) -
            C1929 * C2071 * 72. * C1908 * xc_math::pow(4. * xc_math::pow(C1910, 2), 4) /
                xc_math::pow(xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908, 4);
        const double C2349 =
            (C1886 * xc_math::pow(rhoA, C1886 - 1) * (C1894 / 2. + 0.0042 * C1895 / C1903) +
             C1918 * 0.0042 * xc_math::pow(rhoA, C1886) / C1903) -
            C1925 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 / xc_math::pow(C1903, 2);
        const double C2350 =
            (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                 xc_math::pow(C1909, 2) -
             xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 * C1933) +
            (0.66 / C1909 - C1912) *
                (-8. * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) +
                 8. * C1910 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                     xc_math::pow(4. * xc_math::pow(C1910, 2), 2)) *
                C1931;
        const double C2351 =
            ((0. * C2074 + C2349 * -0.1584e2 * C2074) + C2350 * (-0.1584e2 * C2073 + 0. * C2074)) /
                xc_math::pow(4. * xc_math::pow(C1910, 2), 2) +
            C1931 *
                (xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 0. * C2074 -
                 C2073 * -0.1584e2 * C2074 * 16. * C1910 * 4. * xc_math::pow(C1910, 2)) /
                xc_math::pow(4. * xc_math::pow(C1910, 2), 4);
        const double C2354 =
            (C2204 * (C2075 + 0. * (C2077 + C1912)) + C2351 * C1929) / xc_math::pow(6. * C1908, 2) -
            C1929 * C1929 * (C2075 + 0. * (C2077 + C1912)) * 72. * C1908 /
                xc_math::pow(6. * C1908, 4);
        const double C2355 = ((((((((C2308 + C1933 * C2314) + C1933 * C2317) - C1933 * C2322) +
                                  ((C2038 + C2041) - C2046) * C2208) +
                                 C1931 * C2335) +
                                C1931 * C2338) +
                               C1931 * C2348) -
                              C1931 * C2354) +
                             (((C2059 + C2062) + C2072) - C2078) * C2206;
        const double C2356 = (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) /
                                  xc_math::pow(C1909, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * C1933) -
                             C1931 * (0.66 / C1909 - C1912) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2357 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C1909, 2)) *
                                 C1930 +
                             C2356;
        const double C2358 =
            ((C1886 * xc_math::pow(rhoA, C1886 - 1) * 0.0042 * C1895 * 0.1584e2 * (C2081 + C1912) +
              0.0042 * xc_math::pow(rhoA, C1886) * 0.1584e2 * (C2081 + C1912) * C1918) +
             (0.1584e2 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 + 0. * (C2081 + C1912)) *
                 C2357) +
            (0.1584e2 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 + 0. * (C2081 + C1912)) * C1933;
        const double C2359 =
            ((C2200 * C2082 + C2358 * C1925) /
                 (xc_math::pow(6. * C1908, 2) * xc_math::pow(C1903, 2)) -
             C1929 * C1925 * C2082 * 72. * C1908 * xc_math::pow(C1903, 2) /
                 xc_math::pow(xc_math::pow(6. * C1908, 2) * xc_math::pow(C1903, 2), 2)) -
            C1925 * C1925 * C2082 * xc_math::pow(6. * C1908, 2) * 2 * C1903 /
                xc_math::pow(xc_math::pow(6. * C1908, 2) * xc_math::pow(C1903, 2), 2);
        const double C2360 = (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) /
                                  xc_math::pow(C1909, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * C1933) -
                             C1931 * (0.66 / C1909 - C1912) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2361 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C1909, 2)) *
                                 C1930 +
                             C2360;
        const double C2362 =
            ((C1918 * 0.0042 * C1886 * xc_math::pow(rhoA, C1886 - 1) * 0.1584e2 * (C2085 + C1912) +
              (C1918 * 0. * (C2085 + C1912) +
               0.0042 * xc_math::pow(rhoA, C1886) * 0.1584e2 * (C2085 + C1912)) *
                  C2193) +
             C1918 * 0.0042 * (0.1584e2 * xc_math::pow(rhoA, C1886) + 0. * (C2085 + C1912)) *
                 C2361) +
            C1918 * 0.0042 * (0.1584e2 * xc_math::pow(rhoA, C1886) + 0. * (C2085 + C1912)) * C1933;
        const double C2363 =
            (C1886 * (C1886 - 1) * xc_math::pow(rhoA, C1886 - 2) *
                 (C1894 / 2. + 0.0042 * C1895 / C1903) +
             C1918 * 0.0042 * C1886 * xc_math::pow(rhoA, C1886 - 1) / C1903) -
            C1925 * C1886 * xc_math::pow(rhoA, C1886 - 1) * 0.0042 * C1895 / xc_math::pow(C1903, 2);
        const double C2364 = (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) /
                                  xc_math::pow(C1909, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * C1933) -
                             C1931 * (0.66 / C1909 - C1912) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2365 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C1909, 2)) *
                                 C1930 +
                             C2364;
        const double C2366 = (((0. * (C2089 + C1912) + C2363 * 0.1584e2 * (C2089 + C1912)) +
                               C2365 * (0.1584e2 * C2087 + 0. * (C2089 + C1912))) +
                              C1933 * (0.1584e2 * C2087 + 0. * (C2089 + C1912))) /
                                 xc_math::pow(6. * C1908, 2) +
                             C1929 *
                                 (xc_math::pow(6. * C1908, 2) * 0. * (C2089 + C1912) -
                                  C2087 * 0.1584e2 * (C2089 + C1912) * 72. * C1908) /
                                 xc_math::pow(6. * C1908, 4);
        const double C2367 = (((C2359 - C2362 / (xc_math::pow(6. * C1908, 2) * C1903)) +
                               C1929 * C2086 * 72. * C1908 * C1903 /
                                   xc_math::pow(xc_math::pow(6. * C1908, 2) * C1903, 2)) +
                              C1925 * C2086 * xc_math::pow(6. * C1908, 2) /
                                  xc_math::pow(xc_math::pow(6. * C1908, 2) * C1903, 2)) -
                             C2366;
        const double C2368 =
            (C1886 * xc_math::pow(rhoA, C1886 - 1) * (C1894 / 2. + 0.0042 * C1895 / C1903) +
             C1918 * 0.0042 * xc_math::pow(rhoA, C1886) / C1903) -
            C1925 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 / xc_math::pow(C1903, 2);
        const double C2369 = C1930 * xc_math::sqrt(Pi) * -2 *
                             xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) * 2 * C1909 / 0.4356;
        const double C2370 =
            C1931 * 0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                (xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * xc_math::pow(C1909, 2)) -
            C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * 2 * C1909 /
                xc_math::pow(C1909, 4);
        const double C2371 = (C2369 / (0.66 * xc_math::sqrt(Pi)) + C2370) +
                             C1930 * -1.98 * C1909 / xc_math::pow(C1909, 4);
        const double C2372 =
            ((C2205 * 6. * C2092 * 2.64 * C2095 + C2368 * 6. * C1930 * 2.64 * C2095) +
             C2371 * 6. * C1930 * 2.64 * C2092) /
                xc_math::pow(6. * C1908, 2) -
            C1929 * 6. * C1930 * C2092 * 2.64 * C2095 * 72. * C1908 / xc_math::pow(6. * C1908, 4);
        const double C2373 =
            (C1886 * xc_math::pow(rhoA, C1886 - 1) * (C1894 / 2. + 0.0042 * C1895 / C1903) +
             C1918 * 0.0042 * xc_math::pow(rhoA, C1886) / C1903) -
            C1925 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 / xc_math::pow(C1903, 2);
        const double C2374 =
            2.64 * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)))) * C2373 +
            C1931 * C2097 * 2.64 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2375 = (((C2367 - C2372) - C2208 * 6. * C2098 / xc_math::pow(6. * C1908, 2)) -
                              C2374 * 6. * C1933 / xc_math::pow(6. * C1908, 2)) +
                             C1929 * 6. * C1933 * C2098 * 72. * C1908 / xc_math::pow(6. * C1908, 4);
        const double C2376 =
            (C1886 * xc_math::pow(rhoA, C1886 - 1) * (C1894 / 2. + 0.0042 * C1895 / C1903) +
             C1918 * 0.0042 * xc_math::pow(rhoA, C1886) / C1903) -
            C1925 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 / xc_math::pow(C1903, 2);
        const double C2377 =
            (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                 xc_math::pow(C1909, 2) -
             xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 * C1933) +
            (0.66 / C1909 - C1912) *
                (-8. * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) +
                 8. * C1910 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                     xc_math::pow(4. * xc_math::pow(C1910, 2), 2)) *
                C1931;
        const double C2378 =
            ((C2100 * -2.64 * C2101 * 6. * xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * C2206 +
              C1931 * -2.64 * C2101 * 6. * xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * C2376) +
             C1931 * -2.64 * C2100 * 6. * xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * C2377) +
            C1931 * C2100 * -2.64 * C2101 * 96. * C1910 * 4. * xc_math::pow(C1910, 2) * C1931;
        const double C2379 =
            (C2378 / xc_math::pow(xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908, 2) -
             C1931 * C2102 * 32. * C1910 * 4. * xc_math::pow(C1910, 2) * 6. * C1908 *
                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908 /
                 xc_math::pow(xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908, 4)) -
            C1929 * C2102 * 72. * C1908 * xc_math::pow(4. * xc_math::pow(C1910, 2), 4) /
                xc_math::pow(xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908, 4);
        const double C2380 = (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) /
                                  xc_math::pow(C1909, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * C1933) -
                             C1931 * (0.66 / C1909 - C1912) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2381 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C1909, 2)) *
                                 C1930 +
                             C2380;
        const double C2382 =
            (C1886 * xc_math::pow(rhoA, C1886 - 1) * (C1894 / 2. + 0.0042 * C1895 / C1903) +
             C1918 * 0.0042 * xc_math::pow(rhoA, C1886) / C1903) -
            C1925 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 / xc_math::pow(C1903, 2);
        const double C2383 = (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) /
                                  xc_math::pow(C1909, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * C1933) -
                             C1931 * (0.66 / C1909 - C1912) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2384 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C1909, 2)) *
                                 C1930 +
                             C2383;
        const double C2385 =
            ((((C1929 * 0. * (C2108 + C1912) * 72. * C1908 +
                (C1929 * 0. * (C2108 + C1912) + C2106 * 0.1584e2 * (C2108 + C1912)) * 72. * C1908 *
                    C2204) +
               C1929 * 0.1584e2 * (C2108 + C1912) * 72. * C1908 * C2382) +
              C1929 * (0.1584e2 * C2106 + 0. * (C2108 + C1912)) * 72. * C1908 * C2384) +
             C1929 * (0.1584e2 * C2106 + 0. * (C2108 + C1912)) * 72. * C1908 * C1933) +
            (72. * C1929 * C2106 * 0.1584e2 * (C2108 + C1912) +
             C1929 * 0. * (C2108 + C1912) * 72. * C1908) *
                C1929;
        const double C2386 = ((((xc_math::pow(6. * C1908, 2) * 0. * (C2105 + C1912) +
                                 (xc_math::pow(6. * C1908, 2) * 0. * (C2105 + C1912) +
                                  72. * C1908 * C1929 * 0. * (C2105 + C1912)) *
                                     C1929) +
                                xc_math::pow(6. * C1908, 2) * 0. * (C2105 + C1912) * C2204) +
                               xc_math::pow(6. * C1908, 2) * 0. * (C2105 + C1912) * C2381) +
                              xc_math::pow(6. * C1908, 2) * 0. * (C2105 + C1912) * C1933) +
                             (xc_math::pow(6. * C1908, 2) * 0. * (C2105 + C1912) - 1) * C2385;
        const double C2387 =
            (((C1929 * C2375 - C1929 * C2379) - C2386 * C1929 / xc_math::pow(6. * C1908, 4)) +
             C2110 * 24. * xc_math::pow(6. * C1908, 3) * xc_math::pow(C1929, 2) /
                 xc_math::pow(6. * C1908, 8)) +
            ((C2099 - C2103) - C2110 / xc_math::pow(6. * C1908, 4)) * C2204;
        const double C2388 = (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) /
                                  xc_math::pow(C1909, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * C1933) -
                             C1931 * (0.66 / C1909 - C1912) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2389 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C1909, 2)) *
                                 C1930 +
                             C2388;
        const double C2390 = (((1. - 2.64 * (C2113 + C1912) / (6. * C1908)) * 0.0042 * C1886 *
                                   xc_math::pow(rhoA, C1886 - 1) +
                               C2389 * -0.011088 * xc_math::pow(rhoA, C1886) / (6. * C1908)) +
                              C1933 * -0.011088 * xc_math::pow(rhoA, C1886) / (6. * C1908)) +
                             C1929 * 0.0042 * xc_math::pow(rhoA, C1886) * 0.1584e2 *
                                 (C2113 + C1912) / xc_math::pow(6. * C1908, 2);
        const double C2391 = (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) /
                                  xc_math::pow(C1909, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * C1933) -
                             C1931 * (0.66 / C1909 - C1912) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2392 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C1909, 2)) *
                                 C1930 +
                             C2391;
        const double C2393 =
            (((1. - 2.64 * (C2116 + C1912) / (6. * C1908)) * 0.0042 * C1886 * (C1886 - 1) *
                  xc_math::pow(rhoA, C1886 - 2) +
              C2392 * -0.011088 * C1886 * xc_math::pow(rhoA, C1886 - 1) / (6. * C1908)) +
             C1933 * -0.011088 * C1886 * xc_math::pow(rhoA, C1886 - 1) / (6. * C1908)) +
            C1929 * 0.0042 * C1886 * xc_math::pow(rhoA, C1886 - 1) * 0.1584e2 * (C2116 + C1912) /
                xc_math::pow(6. * C1908, 2);
        const double C2394 = C1930 * xc_math::sqrt(Pi) * -2 *
                             xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) * 2 * C1909 / 0.4356;
        const double C2395 =
            C1931 * 0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                (xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * xc_math::pow(C1909, 2)) -
            C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * 2 * C1909 /
                xc_math::pow(C1909, 4);
        const double C2396 = (C2394 / (0.66 * xc_math::sqrt(Pi)) + C2395) +
                             C1930 * -1.98 * C1909 / xc_math::pow(C1909, 4);
        const double C2397 =
            (((C1930 * 2.64 * C2120 * 0.0042 * C1886 * xc_math::pow(rhoA, C1886 - 1) +
               C2205 * 2.64 * C2120 * 0.0042 * xc_math::pow(rhoA, C1886)) +
              C2396 * C1930 * 0.011088 * xc_math::pow(rhoA, C1886)) /
                 (C1903 * 6. * C1908) -
             C1925 * C1930 * 2.64 * C2120 * 0.0042 * xc_math::pow(rhoA, C1886) * 6. * C1908 /
                 xc_math::pow(C1903 * 6. * C1908, 2)) -
            C1929 * C1930 * 2.64 * C2120 * 0.0042 * xc_math::pow(rhoA, C1886) * 6. * C1903 /
                xc_math::pow(C1903 * 6. * C1908, 2);
        const double C2398 = (((C2200 * C2114 + C2390 * C1925) / xc_math::pow(C1903, 2) +
                               ((-C1925 * C2114 * 2 * C1903) / xc_math::pow(C1903, 4) -
                                (-C2117) / xc_math::pow(C1903, 2)) *
                                   C1925) -
                              C2393 / C1903) +
                             C2397;
        const double C2399 = (1 - xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)))) * 0.0042 *
                                 C1886 * xc_math::pow(rhoA, C1886 - 1) +
                             C1931 * 0.0042 * xc_math::pow(rhoA, C1886) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2400 =
            (((C2398 + C2208 * 2.64 * C2123 / (C1903 * 6. * C1908)) +
              C2399 * 2.64 * C1933 / (C1903 * 6. * C1908)) -
             C1925 * C1933 * 2.64 * C2123 * 6. * C1908 / xc_math::pow(C1903 * 6. * C1908, 2)) -
            C1929 * C1933 * 2.64 * C2123 * 6. * C1903 / xc_math::pow(C1903 * 6. * C1908, 2);
        const double C2401 =
            (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                 xc_math::pow(C1909, 2) -
             xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 * C1933) +
            (0.66 / C1909 - C1912) *
                (-8. * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) +
                 8. * C1910 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                     xc_math::pow(4. * xc_math::pow(C1910, 2), 2)) *
                C1931;
        const double C2402 =
            (xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908 * C1925 +
             C1903 * 16. * C1910 * 4. * xc_math::pow(C1910, 2) * 6. * C1908 * C1931) +
            C1903 * 6. * xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * C1929;
        const double C2403 =
            ((C1931 * -2.64 * C2125 * 0.0042 * C1886 * xc_math::pow(rhoA, C1886 - 1) +
              C2206 * -2.64 * C2125 * 0.0042 * xc_math::pow(rhoA, C1886)) +
             C2401 * C1931 * -0.011088 * xc_math::pow(rhoA, C1886)) /
                C2126 -
            C2402 * C1931 * -2.64 * C2125 * 0.0042 * xc_math::pow(rhoA, C1886) /
                xc_math::pow(C2126, 2);
        const double C2404 = (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) /
                                  xc_math::pow(C1909, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * C1933) -
                             C1931 * (0.66 / C1909 - C1912) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2405 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C1909, 2)) *
                                 C1930 +
                             C2404;
        const double C2406 =
            (((C1929 * 0.1584e2 * (C2129 + C1912) * 0.0042 * C1886 * xc_math::pow(rhoA, C1886 - 1) +
               0. * (C2129 + C1912) * 0.0042 * xc_math::pow(rhoA, C1886)) +
              0.1584e2 * (C2129 + C1912) * 0.0042 * xc_math::pow(rhoA, C1886) * C2204) +
             (C1929 * 0.0066528e1 * xc_math::pow(rhoA, C1886) +
              0. * (C2129 + C1912) * 0.0042 * xc_math::pow(rhoA, C1886)) *
                 C2405) +
            (C1929 * 0.0066528e1 * xc_math::pow(rhoA, C1886) +
             0. * (C2129 + C1912) * 0.0042 * xc_math::pow(rhoA, C1886)) *
                C1933;
        const double C2407 = (((C2400 + C2403) - C2406 / (C1903 * xc_math::pow(6. * C1908, 2))) +
                              C1925 * C2130 * xc_math::pow(6. * C1908, 2) /
                                  xc_math::pow(C1903 * xc_math::pow(6. * C1908, 2), 2)) +
                             C1929 * C2130 * C1903 * 72. * C1908 /
                                 xc_math::pow(C1903 * xc_math::pow(6. * C1908, 2), 2);
        const double C2408 = (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) /
                                  xc_math::pow(C1909, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * C1933) -
                             C1931 * (0.66 / C1909 - C1912) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2409 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C1909, 2)) *
                                 C1930 +
                             C2408;
        const double C2410 =
            ((((1. - 2.64 * (C2133 + C1912) / (6. * C1908)) * C1886 *
                   xc_math::pow(rhoA, C1886 - 1) * 0.0042 * C1895 +
               C2409 * -2.64 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 / (6. * C1908)) +
              C1933 * -2.64 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 / (6. * C1908)) +
             C1929 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 * 0.1584e2 * (C2133 + C1912) /
                 xc_math::pow(6. * C1908, 2)) +
            (1. - 2.64 * (C2133 + C1912) / (6. * C1908)) * 0.0042 * xc_math::pow(rhoA, C1886) *
                C1918;
        const double C2411 = ((-C2410 * C1925 * 2 * C1903) / xc_math::pow(C1903, 4) -
                              C2200 * C2134 * 2 * C1903 / xc_math::pow(C1903, 4)) +
                             C1925 *
                                 (C1925 * C2134 * 2 * C1903 * 4 * xc_math::pow(C1903, 3) -
                                  xc_math::pow(C1903, 4) * 2 * C1925 * C2134) /
                                 xc_math::pow(C1903, 8);
        const double C2412 = (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) /
                                  xc_math::pow(C1909, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * C1933) -
                             C1931 * (0.66 / C1909 - C1912) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2413 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C1909, 2)) *
                                 C1930 +
                             C2412;
        const double C2414 = ((((1. - 2.64 * (C2137 + C1912) / (6. * C1908)) * C1886 * (C1886 - 1) *
                                    xc_math::pow(rhoA, C1886 - 2) * 0.0042 * C1895 +
                                C2413 * -2.64 * C1886 * xc_math::pow(rhoA, C1886 - 1) * 0.0042 *
                                    C1895 / (6. * C1908)) +
                               C1933 * -2.64 * C1886 * xc_math::pow(rhoA, C1886 - 1) * 0.0042 *
                                   C1895 / (6. * C1908)) +
                              C1929 * C1886 * xc_math::pow(rhoA, C1886 - 1) * 0.0042 * C1895 *
                                  0.1584e2 * (C2137 + C1912) / xc_math::pow(6. * C1908, 2)) +
                             (1. - 2.64 * (C2137 + C1912) / (6. * C1908)) * 0.0042 * C1886 *
                                 xc_math::pow(rhoA, C1886 - 1) * C1918;
        const double C2415 = (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) /
                                  xc_math::pow(C1909, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * C1933) -
                             C1931 * (0.66 / C1909 - C1912) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2416 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C1909, 2)) *
                                 C1930 +
                             C2415;
        const double C2417 = (((1. - 2.64 * (C2140 + C1912) / (6. * C1908)) * 0.0042 * C1886 *
                                   xc_math::pow(rhoA, C1886 - 1) +
                               C2416 * -0.011088 * xc_math::pow(rhoA, C1886) / (6. * C1908)) +
                              C1933 * -0.011088 * xc_math::pow(rhoA, C1886) / (6. * C1908)) +
                             C1929 * 0.0042 * xc_math::pow(rhoA, C1886) * 0.1584e2 *
                                 (C2140 + C1912) / xc_math::pow(6. * C1908, 2);
        const double C2418 = (((C2138 * 2 * C1903 / xc_math::pow(C1903, 4) -
                                (-C1918 * C2141 * 2 * C1903) / xc_math::pow(C1903, 4)) *
                                   C1925 -
                               C2414 / xc_math::pow(C1903, 2)) -
                              C2193 * C2141 / xc_math::pow(C1903, 2)) -
                             C2417 * C1918 / xc_math::pow(C1903, 2);
        const double C2419 = C1930 * xc_math::sqrt(Pi) * -2 *
                             xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) * 2 * C1909 / 0.4356;
        const double C2420 =
            C1931 * 0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                (xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * xc_math::pow(C1909, 2)) -
            C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * 2 * C1909 /
                xc_math::pow(C1909, 4);
        const double C2421 = (C2419 / (0.66 * xc_math::sqrt(Pi)) + C2420) +
                             C1930 * -1.98 * C1909 / xc_math::pow(C1909, 4);
        const double C2422 =
            ((C1930 * -2.64 * C2145 * C1886 * xc_math::pow(rhoA, C1886 - 1) * 0.0042 * C1895 -
              2.64 * C2145 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 * C2205) +
             C1930 * -2.64 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 * C2421) +
            C1930 * -2.64 * C2145 * 0.0042 * xc_math::pow(rhoA, C1886) * C1918;
        const double C2423 = (((C2411 - C2418) + C2422 / (xc_math::pow(C1903, 2) * 6. * C1908)) -
                              C1925 * C2146 * 2 * C1903 * 6. * C1908 /
                                  xc_math::pow(xc_math::pow(C1903, 2) * 6. * C1908, 2)) -
                             C1929 * C2146 * 6. * xc_math::pow(C1903, 2) /
                                 xc_math::pow(xc_math::pow(C1903, 2) * 6. * C1908, 2);
        const double C2424 = ((1 - xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)))) * C1886 *
                                  xc_math::pow(rhoA, C1886 - 1) * 0.0042 * C1895 +
                              C1931 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 *
                                  xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                  xc_math::pow(4. * xc_math::pow(C1910, 2), 2)) +
                             (1 - xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)))) * 0.0042 *
                                 xc_math::pow(rhoA, C1886) * C1918;
        const double C2425 = ((C2208 * -2.64 * C2148 + C2424 * -2.64 * C1933) /
                                  (xc_math::pow(C1903, 2) * 6. * C1908) -
                              C1925 * C1933 * -2.64 * C2148 * 2 * C1903 * 6. * C1908 /
                                  xc_math::pow(xc_math::pow(C1903, 2) * 6. * C1908, 2)) -
                             C1929 * C1933 * -2.64 * C2148 * 6. * xc_math::pow(C1903, 2) /
                                 xc_math::pow(xc_math::pow(C1903, 2) * 6. * C1908, 2);
        const double C2426 =
            (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                 xc_math::pow(C1909, 2) -
             xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 * C1933) +
            (0.66 / C1909 - C1912) *
                (-8. * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) +
                 8. * C1910 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                     xc_math::pow(4. * xc_math::pow(C1910, 2), 2)) *
                C1931;
        const double C2427 =
            ((C1931 * 2.64 * C2150 * C1886 * xc_math::pow(rhoA, C1886 - 1) * 0.0042 * C1895 +
              2.64 * C2150 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 * C2206) +
             C1931 * 2.64 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 * C2426) +
            C1931 * 2.64 * C2150 * 0.0042 * xc_math::pow(rhoA, C1886) * C1918;
        const double C2428 =
            (2 * C1903 * xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908 * C1925 +
             xc_math::pow(C1903, 2) * 16. * C1910 * 4. * xc_math::pow(C1910, 2) * 6. * C1908 *
                 C1931) +
            xc_math::pow(C1903, 2) * 6. * xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * C1929;
        const double C2429 = (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) /
                                  xc_math::pow(C1909, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * C1933) -
                             C1931 * (0.66 / C1909 - C1912) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2430 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C1909, 2)) *
                                 C1930 +
                             C2429;
        const double C2431 =
            ((-0.1584e2 * (C2154 + C1912) * C1886 * xc_math::pow(rhoA, C1886 - 1) * 0.0042 * C1895 -
              15.84 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 * C2430) -
             15.84 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 * C1933) -
            15.84 * (C2154 + C1912) * 0.0042 * xc_math::pow(rhoA, C1886) * C1918;
        const double C2432 =
            ((C2204 * C2155 + C2431 * C1929) /
                 (xc_math::pow(C1903, 2) * xc_math::pow(6. * C1908, 2)) -
             C1925 * C1929 * C2155 * 2 * C1903 * xc_math::pow(6. * C1908, 2) /
                 xc_math::pow(xc_math::pow(C1903, 2) * xc_math::pow(6. * C1908, 2), 2)) -
            C1929 * C1929 * C2155 * xc_math::pow(C1903, 2) * 72. * C1908 /
                xc_math::pow(xc_math::pow(C1903, 2) * xc_math::pow(6. * C1908, 2), 2);
        const double C2433 =
            ((((((((C2355 + C2387) + C1918 * C2407) + C2131 * C2193) + C1925 * C2423) +
                C1925 * C2425) +
               C2427 * C1925 / C2152) -
              C2428 * C1925 * C2151 / xc_math::pow(C2152, 2)) -
             C1925 * C2432) +
            (((C2147 + C2149) + C2151 / C2152) - C2156) * C2200;
        const double C2434 = (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) /
                                  xc_math::pow(C1909, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * C1933) -
                             C1931 * (0.66 / C1909 - C1912) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2435 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C1909, 2)) *
                                 C1930 +
                             C2434;
        const double C2436 = (((1. - 2.64 * (C2159 + C1912) / (6. * C1908)) * 0.0042 * C1886 *
                                   xc_math::pow(rhoA, C1886 - 1) +
                               C2435 * -0.011088 * xc_math::pow(rhoA, C1886) / (6. * C1908)) +
                              C1933 * -0.011088 * xc_math::pow(rhoA, C1886) / (6. * C1908)) +
                             C1929 * 0.0042 * xc_math::pow(rhoA, C1886) * 0.1584e2 *
                                 (C2159 + C1912) / xc_math::pow(6. * C1908, 2);
        const double C2437 = (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) /
                                  xc_math::pow(C1909, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * C1933) -
                             C1931 * (0.66 / C1909 - C1912) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2438 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C1909, 2)) *
                                 C1930 +
                             C2437;
        const double C2439 =
            (((((0. * (C2162 + C1912) / xc_math::pow(6. * C1908, 2) +
                 (1 / C1903 + 0. * (C2162 + C1912) / xc_math::pow(6. * C1908, 2)) * C2436) +
                (0. * (C2162 + C1912) / xc_math::pow(6. * C1908, 2) -
                 C2160 / xc_math::pow(C1903, 2)) *
                    C1925) +
               C2204 * 0. * (C2162 + C1912) / xc_math::pow(6. * C1908, 2)) +
              C2438 * 0. * (C2162 + C1912) / xc_math::pow(6. * C1908, 2)) +
             C1933 * 0. * (C2162 + C1912) / xc_math::pow(6. * C1908, 2)) +
            C1929 *
                (xc_math::pow(6. * C1908, 2) * 0. * (C2162 + C1912) -
                 C1929 * 0. * (C2162 + C1912) * 72. * C1908) /
                xc_math::pow(6. * C1908, 4);
        const double C2440 =
            (C1886 * xc_math::pow(rhoA, C1886 - 1) * (C1894 / 2. + 0.0042 * C1895 / C1903) +
             C1918 * 0.0042 * xc_math::pow(rhoA, C1886) / C1903) -
            C1925 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 / xc_math::pow(C1903, 2);
        const double C2441 = C1930 * xc_math::sqrt(Pi) * -2 *
                             xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) * 2 * C1909 / 0.4356;
        const double C2442 =
            C1931 * 0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                (xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * xc_math::pow(C1909, 2)) -
            C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * 2 * C1909 /
                xc_math::pow(C1909, 4);
        const double C2443 = (C2441 / (0.66 * xc_math::sqrt(Pi)) + C2442) +
                             C1930 * -1.98 * C1909 / xc_math::pow(C1909, 4);
        const double C2444 = (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) /
                                  xc_math::pow(C1909, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * C1933) -
                             C1931 * (0.66 / C1909 - C1912) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2445 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C1909, 2)) *
                                 C1930 +
                             C2444;
        const double C2446 =
            ((((((2.64 * C2167 / (6. * C1908) -
                  0. * (C2169 + C1912) / xc_math::pow(6. * C1908, 2)) *
                     C2440 -
                 0. * (C2169 + C1912) / xc_math::pow(6. * C1908, 2)) +
                (2.64 * C2164 / (6. * C1908) - 0. * (C2169 + C1912) / xc_math::pow(6. * C1908, 2)) *
                    C2443) +
               ((-6. * C2164 * 2.64 * C2167) / xc_math::pow(6. * C1908, 2) -
                (xc_math::pow(6. * C1908, 2) * 0. * (C2169 + C1912) -
                 C1929 * 0. * (C2169 + C1912) * 72. * C1908) /
                    xc_math::pow(6. * C1908, 4)) *
                   C1929) -
              C2204 * 0. * (C2169 + C1912) / xc_math::pow(6. * C1908, 2)) -
             C2445 * 0. * (C2169 + C1912) / xc_math::pow(6. * C1908, 2)) -
            C1933 * 0. * (C2169 + C1912) / xc_math::pow(6. * C1908, 2);
        const double C2447 =
            (C1886 * xc_math::pow(rhoA, C1886 - 1) * (C1894 / 2. + 0.0042 * C1895 / C1903) +
             C1918 * 0.0042 * xc_math::pow(rhoA, C1886) / C1903) -
            C1925 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 / xc_math::pow(C1903, 2);
        const double C2448 =
            2.64 * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2)))) * C2447 +
            C1931 * C2171 * 2.64 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2449 = (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) /
                                  xc_math::pow(C1909, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * C1933) -
                             C1931 * (0.66 / C1909 - C1912) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2450 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C1909, 2)) *
                                 C1930 +
                             C2449;
        const double C2451 =
            (((((1 / (6. * C1908) - 0. * (C2174 + C1912) / xc_math::pow(6. * C1908, 2)) * C2448 -
                0. * (C2174 + C1912) / xc_math::pow(6. * C1908, 2)) +
               ((-6. * C2172) / xc_math::pow(6. * C1908, 2) -
                (xc_math::pow(6. * C1908, 2) * 0. * (C2174 + C1912) -
                 C1929 * 0. * (C2174 + C1912) * 72. * C1908) /
                    xc_math::pow(6. * C1908, 4)) *
                   C1929) -
              C2204 * 0. * (C2174 + C1912) / xc_math::pow(6. * C1908, 2)) -
             C2450 * 0. * (C2174 + C1912) / xc_math::pow(6. * C1908, 2)) -
            C1933 * 0. * (C2174 + C1912) / xc_math::pow(6. * C1908, 2);
        const double C2452 =
            (((((C2433 - C1955 * C2439) - C2163 * C2231) + C1967 * C2446) + C2170 * C2243) +
             C1970 * C2451) +
            C2175 * C2246;
        const double C2453 =
            (C1886 * xc_math::pow(rhoA, C1886 - 1) * (C1894 / 2. + 0.0042 * C1895 / C1903) +
             C1918 * 0.0042 * xc_math::pow(rhoA, C1886) / C1903) -
            C1925 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 / xc_math::pow(C1903, 2);
        const double C2454 =
            (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                 xc_math::pow(C1909, 2) -
             xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 * C1933) +
            (0.66 / C1909 - C1912) *
                (-8. * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) +
                 8. * C1910 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                     xc_math::pow(4. * xc_math::pow(C1910, 2), 2)) *
                C1931;
        const double C2455 =
            ((C2453 * -2.64 * C2178 + C2454 * -2.64 * C2177) /
                 (xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908) -
             C1931 * C2177 * -2.64 * C2178 * 16. * C1910 * 4. * xc_math::pow(C1910, 2) * 6. *
                 C1908 /
                 xc_math::pow(xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908, 2)) -
            C1929 * C2177 * -2.64 * C2178 * 6. * xc_math::pow(4. * xc_math::pow(C1910, 2), 2) /
                xc_math::pow(xc_math::pow(4. * xc_math::pow(C1910, 2), 2) * 6. * C1908, 2);
        const double C2456 = (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) /
                                  xc_math::pow(C1909, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * C1933) -
                             C1931 * (0.66 / C1909 - C1912) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2457 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C1909, 2)) *
                                 C1930 +
                             C2456;
        const double C2458 = (((((1 - 0. * (C2181 + C1912) / xc_math::pow(6. * C1908, 2)) * C2455 -
                                 0. * (C2181 + C1912) / xc_math::pow(6. * C1908, 2)) -
                                C2204 * 0. * (C2181 + C1912) / xc_math::pow(6. * C1908, 2)) -
                               C2457 * 0. * (C2181 + C1912) / xc_math::pow(6. * C1908, 2)) -
                              C1933 * 0. * (C2181 + C1912) / xc_math::pow(6. * C1908, 2)) -
                             C1929 *
                                 (xc_math::pow(6. * C1908, 2) * 0. * (C2181 + C1912) -
                                  C1929 * 0. * (C2181 + C1912) * 72. * C1908) /
                                 xc_math::pow(6. * C1908, 4);
        const double C2459 = (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) /
                                  xc_math::pow(C1909, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * C1933) -
                             C1931 * (0.66 / C1909 - C1912) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2460 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C1909, 2)) *
                                 C1930 +
                             C2459;
        const double C2461 =
            (C1886 * xc_math::pow(rhoA, C1886 - 1) * (C1894 / 2. + 0.0042 * C1895 / C1903) +
             C1918 * 0.0042 * xc_math::pow(rhoA, C1886) / C1903) -
            C1925 * xc_math::pow(rhoA, C1886) * 0.0042 * C1895 / xc_math::pow(C1903, 2);
        const double C2462 = (C1930 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) /
                                  xc_math::pow(C1909, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * C1933) -
                             C1931 * (0.66 / C1909 - C1912) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C1910, 2))) * -8. * C1910 /
                                 xc_math::pow(4. * xc_math::pow(C1910, 2), 2);
        const double C2463 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C1909 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C1909, 2)) *
                                 C1930 +
                             C2462;
        const double C2464 =
            (((((0. * (C2184 + C1912) + 0. * (C2187 + C1912)) +
                (0. * (C2184 + C1912) + 0. * (C2187 + C1912)) * C2204) +
               (0. * (C2184 + C1912) + 0. * (C2187 + C1912)) * C2460) +
              (0. * (C2184 + C1912) + (0.1584e2 * C2185 + 0. * (C2187 + C1912))) * C1933) +
             (0. * (C2184 + C1912) + 0.1584e2 * (C2187 + C1912)) * C2461) +
            (0. * (C2184 + C1912) + (0.1584e2 * C2185 + 0. * (C2187 + C1912))) * C2463;
        const double C2465 = ((((C2452 + C1968 * C2458) + C2182 * C2244) -
                               C2242 * C2188 / xc_math::pow(6. * C1908, 2)) -
                              C2464 * C1966 / xc_math::pow(6. * C1908, 2)) +
                             C1929 * C1966 * C2188 * 72. * C1908 / xc_math::pow(6. * C1908, 4);
        tensor.upper[0] = C2465;

        const double C2466 = 4. * Pi;
        const double C2467 = 9. * Pi;
        const double C2468 = rhoA + 1e-16;
        const double C2469 = -2. / 3.;
        const double C2470 = 1. / 3.;
        const double C2471 = 4. / 3.;
        const double C2472 = 5. / 3.;
        const double C2473 = 8. / 3.;
        const double C2474 = 9. / 3.;
        const double C2475 = 12. / 3.;
        const double C2476 = 24. / 3.;
        const double C2477 = xc_math::sqrt(sigmaAa);
        const double C2478 = 2 * C2477;
        const double C2479 = 3. / C2466;
        const double C2480 = xc_math::pow(C2468, C2469);
        const double C2481 = xc_math::pow(C2468, C2470);
        const double C2482 = xc_math::pow(C2468, C2471);
        const double C2483 = xc_math::pow(C2468, C2472);
        const double C2484 = xc_math::pow(C2468, C2473);
        const double C2485 = xc_math::pow(C2468, C2474);
        const double C2486 = xc_math::pow(C2468, C2475);
        const double C2487 = xc_math::pow(C2468, C2476);
        const double C2488 = xc_math::pow(rhoA, C2470);
        const double C2489 = xc_math::pow(rhoA, C2471);
        const double C2490 = 2. * C2484;
        const double C2491 = 3. * C2484;
        const double C2492 = 4. * C2480;
        const double C2493 = 4. * C2481;
        const double C2494 = 4. * C2488;
        const double C2495 = 16. * C2483;
        const double C2496 = 24. * C2483;
        const double C2497 = C2481 * sigmaAa;
        const double C2498 = sigmaAa * C2480;
        const double C2499 = C2477 / C2482;
        const double C2500 = xc_math::pow(C2479, C2470);
        const double C2501 = -8. * C2497;
        const double C2502 = -8. * C2498;
        const double C2503 = -0.0672 * C2497;
        const double C2504 = 3. * C2500;
        const double C2505 = C2477 * C2492;
        const double C2506 = C2477 * C2493;
        const double C2507 = C2482 * C2491;
        const double C2508 = C2482 * C2496;
        const double C2509 = C2484 * C2493;
        const double C2510 = excgrid::internal::AsinhOverX(C2499);
        const double C2511 = excgrid::internal::AsinhOverXDerivX2(C2499);
        const double C2512 = excgrid::internal::AsinhOverXDeriv2X2(C2499);
        const double C2513 = xc_math::pow(C2499, 2);
        const double C2514 = 0.0084 * C2513;
        const double C2515 = 3. * C2509;
        const double C2516 = C2486 * C2507;
        const double C2517 = C2510 * C2501;
        const double C2518 = C2510 * C2502;
        const double C2519 = C2511 * C2478;
        const double C2520 = C2512 * C2478;
        const double C2521 = C2513 * C2510;
        const double C2522 = C2513 + 1.;
        const double C2523 = xc_math::pow(C2507, 2);
        const double C2524 = 0.0252 * C2521;
        const double C2525 = 3. * C2516;
        const double C2526 = C2519 * C2505;
        const double C2527 = C2519 * C2506;
        const double C2528 = C2520 * C2506;
        const double C2529 = C2508 + C2515;
        const double C2530 = C2517 / C2507;
        const double C2531 = C2518 / 3.;
        const double C2532 = xc_math::sqrt(C2522);
        const double C2533 = 2 * C2532;
        const double C2534 = C2485 * C2527;
        const double C2535 = C2497 * C2527;
        const double C2536 = C2517 * C2529;
        const double C2537 = C2524 + 1.;
        const double C2538 = 1. / C2532;
        const double C2539 = C2526 / 3.;
        const double C2540 = C2527 / 3.;
        const double C2541 = C2528 / 3.;
        const double C2542 = 2. * C2537;
        const double C2543 = 8. * C2535;
        const double C2544 = 12. * C2534;
        const double C2545 = C2507 * C2533;
        const double C2546 = C2537 * C2503;
        const double C2547 = C2510 + C2538;
        const double C2548 = -C2540;
        const double C2549 = -C2541;
        const double C2550 = C2514 / C2537;
        const double C2551 = C2536 / 3.;
        const double C2552 = xc_math::pow(C2537, 2);
        const double C2553 = C2513 * C2547;
        const double C2554 = C2545 * C2522;
        const double C2555 = C2547 * C2501;
        const double C2556 = C2552 * C2490;
        const double C2557 = C2552 * C2495;
        const double C2558 = C2504 + C2550;
        const double C2559 = C2543 / C2525;
        const double C2560 = C2544 / 9.;
        const double C2561 = C2546 / C2507;
        const double C2562 = C2548 / C2486;
        const double C2563 = C2549 / C2486;
        const double C2564 = 0.0252 * C2553;
        const double C2565 = C2513 * C2562;
        const double C2566 = C2562 * C2501;
        const double C2567 = C2563 * C2478;
        const double C2568 = C2467 / C2558;
        const double C2569 = C2501 / C2554;
        const double C2570 = C2555 / C2507;
        const double C2571 = C2557 / 3.;
        const double C2572 = xc_math::pow(C2558, 2);
        const double C2573 = C2567 * C2506;
        const double C2574 = C2531 + C2566;
        const double C2575 = C2565 + C2530;
        const double C2576 = C2542 - C2564;
        const double C2577 = C2562 - C2569;
        const double C2578 = xc_math::sqrt(C2568);
        const double C2579 = 0.0252 * C2575;
        const double C2580 = 0.0504 * C2575;
        const double C2581 = 2 * C2578;
        const double C2582 = C2489 * C2576;
        const double C2583 = C2507 * C2574;
        const double C2584 = C2513 * C2577;
        const double C2585 = C2575 * C2537;
        const double C2586 = C2576 * C2494;
        const double C2587 = C2577 * C2501;
        const double C2588 = C2578 * C2480;
        const double C2589 = C2578 * C2481;
        const double C2590 = C2539 + C2573;
        const double C2591 = 0.0042 * C2582;
        const double C2592 = 2. * C2589;
        const double C2593 = C2486 * C2590;
        const double C2594 = C2513 * C2579;
        const double C2595 = C2572 * C2581;
        const double C2596 = C2585 * C2490;
        const double C2597 = C2585 * C2495;
        const double C2598 = C2584 + C2570;
        const double C2599 = C2583 - C2551;
        const double C2600 = C2586 / 3.;
        const double C2601 = C2588 / 3.;
        const double C2602 = 0.0084 * C2594;
        const double C2603 = 0.0252 * C2598;
        const double C2604 = 0.0504 * C2596;
        const double C2605 = C2552 * C2595;
        const double C2606 = 0.33 / C2592;
        const double C2607 = C2593 / 3.;
        const double C2608 = C2599 / C2523;
        const double C2609 = xc_math::pow(C2592, 2);
        const double C2610 = C2571 + C2604;
        const double C2611 = C2560 - C2607;
        const double C2612 = C2561 - C2602;
        const double C2613 = C2580 - C2603;
        const double C2614 = excgrid::internal::SrB88B0(C2606);
        const double C2615 = excgrid::internal::SrB88B1(C2606);
        const double C2616 = C2489 * C2613;
        const double C2617 = C2513 * C2611;
        const double C2618 = C2613 * C2494;
        const double C2619 = C2614 * C2591;
        const double C2620 = Pi * C2612;
        const double C2621 = 9. * C2620;
        const double C2622 = C2616 + C2600;
        const double C2623 = C2617 / C2487;
        const double C2624 = 0.0042 * C2622;
        const double C2625 = C2481 * C2621;
        const double C2626 = C2623 + C2559;
        const double C2627 = C2614 * C2624;
        const double C2628 = C2626 + C2608;
        const double C2629 = C2625 / C2605;
        const double C2630 = C2601 - C2629;
        const double C2631 = 0.66 * C2630;
        const double C2632 = C2615 * C2631;
        const double C2633 = -C2632;
        const double C2634 = C2633 / C2609;
        const double C2635 = C2634 * C2591;
        const double C2636 = C2627 + C2635;
        tensor.upper[4] =
            -(xc_math::pow(C2556, 2) *
                  ((C2556 *
                        ((C2614 * 0.0042 *
                              ((C2489 * (0.0504 * C2628 -
                                         0.0252 * ((C2513 * (C2611 / C2487 -
                                                             (C2554 * C2502 / 3. -
                                                              -8. * C2497 *
                                                                  (C2545 * C2501 / C2507 +
                                                                   (C2507 * -16. * C2497 / C2545 +
                                                                    2 * C2532 * C2529 / 3.) *
                                                                       C2522)) /
                                                                 xc_math::pow(C2554, 2)) +
                                                    C2587 / C2507) +
                                                   (C2507 * (C2547 * C2502 / 3. + C2587) -
                                                    C2555 * C2529 / 3.) /
                                                       C2523)) +
                                C2618 / 3.) +
                               (C2576 * 4. * xc_math::pow(rhoA, C2469) / 3. + C2618) / 3.) +
                          C2634 * C2624) +
                         (-0.0042 * C2622 * C2632 / C2609 +
                          0.0042 * C2582 *
                              (C2632 * 4. * C2630 * C2592 -
                               C2609 *
                                   (C2615 * 0.66 *
                                        ((C2578 * -2. * xc_math::pow(C2468, -5. / 3.) / 3. -
                                          C2480 * C2621 / C2605) /
                                             3. -
                                         (C2605 * (C2481 * 9. * Pi *
                                                       ((C2507 * (C2537 * -0.0672 * C2498 / 3. +
                                                                  0.0252 * C2575 * C2503) -
                                                         C2546 * C2529 / 3.) /
                                                            C2523 -
                                                        0.0084 * (C2513 * 0.0252 * C2628 +
                                                                  0.0252 * C2575 * C2501 / C2507)) +
                                                   9. * C2620 * C2480 / 3.) -
                                          C2625 * (C2552 * (C2572 * -18. * C2620 / C2605 +
                                                            2 * C2578 * C2558 * 2 * C2612 / C2552) +
                                                   0.0504 * C2585 * C2595)) /
                                             xc_math::pow(C2605, 2)) +
                                    (-excgrid::internal::SrB88B2(C2606) * C2631) / C2609 * C2631)) /
                              xc_math::pow(C2592, 4))) +
                    C2610 * C2636) -
                   (C2619 *
                        ((C2552 * 80. * xc_math::pow(C2468, 2. / 3.) / 3. + 0.0504 * C2597) / 3. +
                         0.0504 * (C2597 / 3. + (C2575 * C2579 + C2628 * C2537) * C2490)) +
                    C2636 * C2610)) -
              (C2556 * C2636 - C2619 * C2610) * 2 * C2610 * C2556) /
            xc_math::pow(C2556, 4);

        const double C2637 = 4. * Pi;
        const double C2638 = 9. * Pi;
        const double C2639 = rhoA + 1e-16;
        const double C2640 = sigmaAa + SigmaGuard;
        const double C2641 = -2. / 3.;
        const double C2642 = 1. / 3.;
        const double C2643 = 4. / 3.;
        const double C2644 = 5. / 3.;
        const double C2645 = 8. / 3.;
        const double C2646 = 12. / 3.;
        const double C2647 = 3. / C2637;
        const double C2648 = xc_math::sqrt(C2640);
        const double C2649 = xc_math::pow(C2639, C2641);
        const double C2650 = xc_math::pow(C2639, C2642);
        const double C2651 = xc_math::pow(C2639, C2643);
        const double C2652 = xc_math::pow(C2639, C2644);
        const double C2653 = xc_math::pow(C2639, C2645);
        const double C2654 = xc_math::pow(C2639, C2646);
        const double C2655 = xc_math::pow(rhoA, C2642);
        const double C2656 = xc_math::pow(rhoA, C2643);
        const double C2657 = -8. * C2650;
        const double C2658 = 0.0084 * C2648;
        const double C2659 = 2 * C2648;
        const double C2660 = 2. * C2653;
        const double C2661 = 3. * C2653;
        const double C2662 = 3. * C2654;
        const double C2663 = 4. * C2650;
        const double C2664 = 4. * C2655;
        const double C2665 = 16. * C2652;
        const double C2666 = C2648 * C2653;
        const double C2667 = C2650 * sigmaAa;
        const double C2668 = C2648 / C2651;
        const double C2669 = xc_math::pow(C2647, C2642);
        const double C2670 = -8. * C2667;
        const double C2671 = -0.0672 * C2667;
        const double C2672 = 2 * C2666;
        const double C2673 = 3. * C2669;
        const double C2674 = C2648 * C2663;
        const double C2675 = C2651 * C2661;
        const double C2676 = C2654 * C2666;
        const double C2677 = excgrid::internal::AsinhOverX(C2668);
        const double C2678 = excgrid::internal::AsinhOverXDerivX2(C2668);
        const double C2679 = excgrid::internal::AsinhOverXDeriv2X2(C2668);
        const double C2680 = xc_math::pow(C2668, 2);
        const double C2681 = 0.0084 * C2680;
        const double C2682 = C2677 * C2648;
        const double C2683 = C2677 * C2657;
        const double C2684 = C2677 * C2670;
        const double C2685 = C2678 * C2659;
        const double C2686 = C2679 * C2659;
        const double C2687 = C2680 * C2677;
        const double C2688 = C2680 + 1.;
        const double C2689 = C2678 / C2648;
        const double C2690 = 0.0252 * C2687;
        const double C2691 = C2685 * C2663;
        const double C2692 = C2685 * C2674;
        const double C2693 = C2682 / C2666;
        const double C2694 = C2684 / C2675;
        const double C2695 = C2685 / C2672;
        const double C2696 = C2686 / C2672;
        const double C2697 = xc_math::sqrt(C2688);
        const double C2698 = 2 * C2697;
        const double C2699 = C2648 * C2692;
        const double C2700 = C2680 * C2695;
        const double C2701 = C2695 * C2670;
        const double C2702 = C2696 * C2659;
        const double C2703 = C2690 + 1.;
        const double C2704 = 1. / C2697;
        const double C2705 = C2691 / C2659;
        const double C2706 = C2692 / 3.;
        const double C2707 = 2. * C2703;
        const double C2708 = C2666 * C2698;
        const double C2709 = C2675 * C2698;
        const double C2710 = C2703 * C2658;
        const double C2711 = C2703 * C2671;
        const double C2712 = C2677 + C2704;
        const double C2713 = C2683 + C2701;
        const double C2714 = C2689 + C2702;
        const double C2715 = C2700 + C2693;
        const double C2716 = -C2706;
        const double C2717 = C2681 / C2703;
        const double C2718 = C2699 / 3.;
        const double C2719 = xc_math::pow(C2703, 2);
        const double C2720 = 0.0252 * C2715;
        const double C2721 = 0.0504 * C2715;
        const double C2722 = C2680 * C2712;
        const double C2723 = C2708 * C2688;
        const double C2724 = C2709 * C2688;
        const double C2725 = C2712 * C2648;
        const double C2726 = C2712 * C2670;
        const double C2727 = C2714 * C2674;
        const double C2728 = C2715 * C2703;
        const double C2729 = C2719 * C2660;
        const double C2730 = C2719 * C2665;
        const double C2731 = C2673 + C2717;
        const double C2732 = -C2718;
        const double C2733 = C2710 / C2666;
        const double C2734 = C2711 / C2675;
        const double C2735 = C2713 / C2675;
        const double C2736 = C2716 / C2654;
        const double C2737 = 0.0252 * C2722;
        const double C2738 = C2680 * C2720;
        const double C2739 = C2680 * C2736;
        const double C2740 = C2728 * C2660;
        const double C2741 = C2705 + C2727;
        const double C2742 = C2638 / C2731;
        const double C2743 = C2648 / C2723;
        const double C2744 = C2670 / C2724;
        const double C2745 = C2725 / C2666;
        const double C2746 = C2726 / C2675;
        const double C2747 = C2730 / 3.;
        const double C2748 = C2732 / C2676;
        const double C2749 = xc_math::pow(C2731, 2);
        const double C2750 = 0.0084 * C2738;
        const double C2751 = C2680 * C2741;
        const double C2752 = C2739 + C2694;
        const double C2753 = C2695 - C2743;
        const double C2754 = C2707 - C2737;
        const double C2755 = C2736 - C2744;
        const double C2756 = xc_math::sqrt(C2742);
        const double C2757 = 0.0252 * C2752;
        const double C2758 = 0.0504 * C2752;
        const double C2759 = 2 * C2756;
        const double C2760 = C2656 * C2754;
        const double C2761 = C2680 * C2753;
        const double C2762 = C2680 * C2755;
        const double C2763 = C2752 * C2703;
        const double C2764 = C2754 * C2664;
        const double C2765 = C2756 * C2649;
        const double C2766 = C2756 * C2650;
        const double C2767 = C2733 - C2750;
        const double C2768 = C2751 / C2662;
        const double C2769 = 0.0042 * C2760;
        const double C2770 = 2. * C2766;
        const double C2771 = C2680 * C2757;
        const double C2772 = C2749 * C2759;
        const double C2773 = C2763 * C2660;
        const double C2774 = Pi * C2767;
        const double C2775 = C2761 + C2745;
        const double C2776 = C2762 + C2746;
        const double C2777 = C2748 - C2768;
        const double C2778 = C2764 / 3.;
        const double C2779 = C2765 / 3.;
        const double C2780 = 0.0084 * C2771;
        const double C2781 = 0.0252 * C2775;
        const double C2782 = 0.0252 * C2776;
        const double C2783 = 0.0504 * C2773;
        const double C2784 = 9. * C2774;
        const double C2785 = C2719 * C2772;
        const double C2786 = C2777 + C2735;
        const double C2787 = 0.33 / C2770;
        const double C2788 = xc_math::pow(C2770, 2);
        const double C2789 = C2650 * C2784;
        const double C2790 = C2747 + C2783;
        const double C2791 = C2721 - C2781;
        const double C2792 = C2734 - C2780;
        const double C2793 = C2758 - C2782;
        const double C2794 = excgrid::internal::SrB88B0(C2787);
        const double C2795 = excgrid::internal::SrB88B1(C2787);
        const double C2796 = -0.66 * C2789;
        const double C2797 = C2656 * C2791;
        const double C2798 = C2656 * C2793;
        const double C2799 = C2794 * C2769;
        const double C2800 = Pi * C2792;
        const double C2801 = 9. * C2800;
        const double C2802 = C2795 * C2796;
        const double C2803 = C2798 + C2778;
        const double C2804 = 0.0042 * C2803;
        const double C2805 = C2650 * C2801;
        const double C2806 = C2802 / C2785;
        const double C2807 = C2794 * C2804;
        const double C2808 = -C2806;
        const double C2809 = C2805 / C2785;
        const double C2810 = C2779 - C2809;
        const double C2811 = C2808 / C2788;
        const double C2812 = 0.66 * C2810;
        const double C2813 = C2795 * C2812;
        const double C2814 = -C2813;
        const double C2815 = C2814 / C2788;
        const double C2816 = C2815 * C2769;
        const double C2817 = C2807 + C2816;
        tensor.upper[7] =
            -(xc_math::pow(C2729, 2) *
                  ((C2729 *
                        ((C2794 * 0.0042 *
                              (C2656 * (0.0504 * C2786 -
                                        0.0252 * ((C2680 * ((-C2741 / 3.) / C2654 -
                                                            (C2724 * C2657 -
                                                             -8. * C2667 *
                                                                 (C2709 * C2648 / C2666 +
                                                                  C2688 * C2675 * C2659 / C2708)) /
                                                                xc_math::pow(C2724, 2)) +
                                                   C2755 * C2648 / C2666) +
                                                  (C2712 * C2657 + C2753 * C2670) / C2675)) +
                               C2791 * C2664 / 3.) +
                          C2811 * C2804) +
                         (-0.0042 * C2797 * C2813 / C2788 +
                          0.0042 * C2760 *
                              (C2813 * 2. * C2766 * -4. * C2789 / C2785 -
                               C2788 *
                                   (C2795 * 0.66 *
                                        ((-C2649 * C2784 / C2719) / (3. * C2772) -
                                         (C2785 * C2650 * 9. * Pi *
                                              ((C2703 * -0.0672 * C2650 + 0.0252 * C2715 * C2671) /
                                                   C2675 -
                                               0.0084 * (C2680 * 0.0252 * C2786 +
                                                         0.0252 * C2752 * C2648 / C2666)) -
                                          C2805 * (C2719 * (C2749 * -18. * C2774 / C2785 +
                                                            2 * C2756 * C2731 * 2 * C2767 / C2719) +
                                                   0.0504 * C2728 * C2772)) /
                                             xc_math::pow(C2785, 2)) +
                                    (-excgrid::internal::SrB88B2(C2787) * C2796 / C2785) / C2788 *
                                        C2812)) /
                              xc_math::pow(C2770, 4))) +
                    0.0504 * C2740 * C2817) -
                   (C2799 * (0.0504 * C2728 * C2665 / 3. +
                             0.0504 * (C2752 * C2720 + C2786 * C2703) * C2660) +
                    (C2794 * 0.0042 * C2797 + C2811 * C2769) * C2790)) -
              (C2729 * C2817 - C2799 * C2790) * 0.1008 * C2740 * C2729) /
            xc_math::pow(C2729, 4);

        const double C2818 = 4. * Pi;
        const double C2819 = 9. * Pi;
        const double C2820 = rhoA + 1e-16;
        const double C2821 = 1. / 3.;
        const double C2822 = 4. / 3.;
        const double C2823 = 8. / 3.;
        const double C2824 = 16. / 3.;
        const double C2825 = xc_math::sqrt(sigmaAa);
        const double C2826 = 3. / C2818;
        const double C2827 = xc_math::pow(C2820, C2821);
        const double C2828 = xc_math::pow(C2820, C2822);
        const double C2829 = xc_math::pow(C2820, C2823);
        const double C2830 = xc_math::pow(C2820, C2824);
        const double C2831 = xc_math::pow(rhoA, C2822);
        const double C2832 = 2. * C2829;
        const double C2833 = C2825 / C2828;
        const double C2834 = xc_math::pow(C2826, C2821);
        const double C2835 = 3. * C2834;
        const double C2836 = excgrid::internal::AsinhOverX(C2833);
        const double C2837 = excgrid::internal::AsinhOverXDerivX2(C2833);
        const double C2838 = excgrid::internal::AsinhOverXDeriv2X2(C2833);
        const double C2839 = xc_math::pow(C2833, 2);
        const double C2840 = 0.0084 * C2839;
        const double C2841 = C2839 * C2836;
        const double C2842 = C2839 + 1.;
        const double C2843 = C2836 / C2829;
        const double C2844 = C2837 / C2829;
        const double C2845 = C2837 / C2830;
        const double C2846 = C2838 / C2829;
        const double C2847 = 0.0252 * C2841;
        const double C2848 = C2839 * C2844;
        const double C2849 = C2839 * C2846;
        const double C2850 = C2844 / C2829;
        const double C2851 = xc_math::sqrt(C2842);
        const double C2852 = C2842 * C2851;
        const double C2853 = C2847 + 1.;
        const double C2854 = C2848 + C2843;
        const double C2855 = 1. / C2851;
        const double C2856 = C2849 / C2829;
        const double C2857 = 0.0084 * C2853;
        const double C2858 = 0.0252 * C2854;
        const double C2859 = 0.0504 * C2854;
        const double C2860 = 2. * C2853;
        const double C2861 = C2852 * 2;
        const double C2862 = C2854 * C2853;
        const double C2863 = C2836 + C2855;
        const double C2864 = C2856 + C2845;
        const double C2865 = C2840 / C2853;
        const double C2866 = xc_math::pow(C2853, 2);
        const double C2867 = C2839 * C2858;
        const double C2868 = C2839 * C2863;
        const double C2869 = C2861 * C2829;
        const double C2870 = C2862 * C2832;
        const double C2871 = C2866 * C2832;
        const double C2872 = C2835 + C2865;
        const double C2873 = C2864 + C2850;
        const double C2874 = C2857 / C2829;
        const double C2875 = C2863 / C2829;
        const double C2876 = 0.0084 * C2867;
        const double C2877 = 0.0252 * C2868;
        const double C2878 = 0.0504 * C2870;
        const double C2879 = 1 / C2869;
        const double C2880 = C2819 / C2872;
        const double C2881 = xc_math::pow(C2872, 2);
        const double C2882 = C2844 - C2879;
        const double C2883 = C2860 - C2877;
        const double C2884 = C2874 - C2876;
        const double C2885 = xc_math::sqrt(C2880);
        const double C2886 = 2 * C2885;
        const double C2887 = C2831 * C2883;
        const double C2888 = C2839 * C2882;
        const double C2889 = C2885 * C2827;
        const double C2890 = Pi * C2884;
        const double C2891 = C2882 / C2829;
        const double C2892 = 0.0042 * C2887;
        const double C2893 = 2. * C2889;
        const double C2894 = 9. * C2890;
        const double C2895 = C2881 * C2886;
        const double C2896 = C2888 + C2875;
        const double C2897 = 0.0252 * C2896;
        const double C2898 = C2827 * C2894;
        const double C2899 = C2866 * C2895;
        const double C2900 = 0.33 / C2893;
        const double C2901 = xc_math::pow(C2893, 2);
        const double C2902 = -0.66 * C2898;
        const double C2903 = C2859 - C2897;
        const double C2904 = excgrid::internal::SrB88B0(C2900);
        const double C2905 = excgrid::internal::SrB88B1(C2900);
        const double C2906 = xc_math::pow(C2899, 2);
        const double C2907 = C2831 * C2903;
        const double C2908 = C2904 * C2892;
        const double C2909 = C2905 * C2902;
        const double C2910 = 0.0042 * C2907;
        const double C2911 = C2909 / C2899;
        const double C2912 = C2904 * C2910;
        const double C2913 = -C2911;
        const double C2914 = C2913 / C2901;
        const double C2915 = C2914 * C2892;
        const double C2916 = C2912 + C2915;
        tensor.upper[9] =
            -(xc_math::pow(C2871, 2) *
                  ((C2871 *
                        ((C2904 * 0.0042 * C2831 *
                              (0.0504 * C2873 -
                               0.0252 *
                                   ((C2839 * (C2846 / C2829 -
                                              (-2 * (C2842 / (C2851 * 2 * C2829) + C2851 / C2829) *
                                               C2829) /
                                                  xc_math::pow(C2869, 2)) +
                                     C2891) +
                                    C2891)) +
                          C2914 * C2910) +
                         (-0.0042 * C2907 * C2909 / (C2899 * C2901) +
                          0.0042 * C2887 *
                              (2. * C2889 * -4. * C2898 * C2909 / C2906 -
                               C2901 *
                                   (C2899 * (C2905 * -0.66 * C2827 * 9. * Pi *
                                                 (0.00021168 * C2854 / C2829 -
                                                  0.0084 * (C2839 * 0.0252 * C2873 +
                                                            C2854 * 0.0252 / C2829)) +
                                             (-excgrid::internal::SrB88B2(C2900) * C2902 / C2899) /
                                                 C2901 * C2902) -
                                    C2909 * (C2866 * (C2884 * Pi * -18. / (C2885 * 2 * C2866) +
                                                      2 * C2885 * C2872 * 2 * C2884 / C2866) +
                                             0.0504 * C2862 * C2895)) /
                                   C2906) /
                              xc_math::pow(C2893, 4))) +
                    0.0504 * C2870 * C2916) -
                   (C2908 * 0.0504 * (C2854 * C2858 + C2873 * C2853) * C2832 + C2916 * C2878)) -
              (C2871 * C2916 - C2908 * C2878) * 0.1008 * C2870 * C2871) /
            xc_math::pow(C2871, 4);

    } else
    {
        const double C3952 = 4. * Pi;
        const double C3953 = 9. * Pi;
        const double C3954 = rhoA + 1e-16;
        const double C3955 = 1. / 3.;
        const double C3956 = 4. / 3.;
        const double C3957 = xc_math::sqrt(sigmaAa);
        const double C3958 = 0.0252 * C3957;
        const double C3959 = 3. / C3952;
        const double C3960 = xc_math::pow(C3954, C3955);
        const double C3961 = xc_math::pow(C3954, C3956);
        const double C3962 = C3957 / C3961;
        const double C3963 = xc_math::pow(C3959, C3955);
        const double C3964 = 3. * C3963;
        const double C3965 = xc_math::pow(C3962, 2);
        const double C3966 = 0.0084 * C3965;
        const double C3967 = C3965 + 1.;
        const double C3968 = xc_math::sqrt(C3967);
        const double C3969 = C3962 + C3968;
        const double C3970 = xc_math::log(C3969);
        const double C3971 = C3970 * C3958;
        const double C3972 = C3971 / C3961;
        const double C3973 = C3972 + 1.;
        const double C3974 = C3966 / C3973;
        const double C3975 = C3964 + C3974;
        const double C3976 = C3953 / C3975;
        const double C3977 = xc_math::sqrt(C3976);
        const double C3978 = C3977 * C3960;
        const double C3979 = 2. * C3978;
        const double C3980 = C3979 / 0.66;
        const double C3982 = 1;
        const double C3983 = C3955 * xc_math::pow(C3954, C3955 - 1) * C3982;
        const double C3984 = C3956 * xc_math::pow(C3954, C3956 - 1) * C3982;
        const double C3985 =
            (-C3984 * xc_math::sqrt(sigmaAa + SigmaGuard)) / xc_math::pow(C3961, 2);
        const double C3986 = 2 * C3962 * C3985;
        const double C3987 = 0.0084 * C3986;
        const double C3988 = C3986;
        const double C3989 = C3985 + C3988 / (2 * xc_math::sqrt(C3967));
        const double C3990 = C3989 / C3969;
        const double C3991 = C3958 * C3990;
        const double C3992 = C3991 / C3961 - C3984 * C3971 / xc_math::pow(C3961, 2);
        const double C3993 = C3992;
        const double C3994 = C3987 / C3973 - C3993 * C3966 / xc_math::pow(C3973, 2);
        const double C3995 = C3994;
        const double C3996 = (-C3995 * C3953) / xc_math::pow(C3975, 2);
        const double C3997 =
            C3996 * C3960 / (2 * xc_math::sqrt(C3976)) + xc_math::sqrt(C3976) * C3983;
        const double C3998 = 2. * C3997;
        const double C3999 = C3998 / 0.66;
        const double C4154 =
            C3955 * (C3955 - 1) * xc_math::pow(C3954, C3955 - 2) * xc_math::pow(C3982, 2);
        const double C4155 =
            C3956 * (C3956 - 1) * xc_math::pow(C3954, C3956 - 2) * xc_math::pow(C3982, 2);
        const double C4156 = C3984 * C3984 * xc_math::sqrt(sigmaAa + SigmaGuard) * 2 * C3961 /
                                 xc_math::pow(C3961, 4) -
                             C4155 * xc_math::sqrt(sigmaAa + SigmaGuard) / xc_math::pow(C3961, 2);
        const double C4157 = 2 * xc_math::pow(C3985, 2) + 2 * C3962 * C4156;
        const double C4158 = 0.0084 * C4157;
        const double C4159 = C4157;
        const double C4160 = (C4156 + C4159 / (2 * xc_math::sqrt(C3967))) -
                             xc_math::pow(C3988, 2) /
                                 (xc_math::sqrt(C3967) * xc_math::pow(2 * xc_math::sqrt(C3967), 2));
        const double C4161 = C4160 / C3969 - xc_math::pow(C3989, 2) / xc_math::pow(C3969, 2);
        const double C4162 = C3958 * C4161;
        const double C4163 =
            ((C4162 / C3961 + ((-C3991) / xc_math::pow(C3961, 2) -
                               (-C3984 * C3971 * 2 * C3961) / xc_math::pow(C3961, 4)) *
                                  C3984) -
             C4155 * C3971 / xc_math::pow(C3961, 2)) -
            C3991 * C3984 / xc_math::pow(C3961, 2);
        const double C4164 = C4163;
        const double C4165 =
            ((C4158 / C3973 + ((-C3987) / xc_math::pow(C3973, 2) -
                               (-C3993 * C3966 * 2 * C3973) / xc_math::pow(C3973, 4)) *
                                  C3993) -
             C4164 * C3966 / xc_math::pow(C3973, 2)) -
            C3987 * C3993 / xc_math::pow(C3973, 2);
        const double C4166 = C4165;
        const double C4167 = C3995 * C3995 * C3953 * 2 * C3975 / xc_math::pow(C3975, 4) -
                             C4166 * C3953 / xc_math::pow(C3975, 2);
        const double C4168 =
            ((C4167 * C3960 + C3983 * C3996) / (2 * xc_math::sqrt(C3976)) +
             (C3983 / (2 * xc_math::sqrt(C3976)) -
              C3996 * C3960 / (xc_math::sqrt(C3976) * xc_math::pow(2 * xc_math::sqrt(C3976), 2))) *
                 C3996) +
            xc_math::sqrt(C3976) * C4154;
        const double C4169 = 2. * C4168;
        const double C4170 = C4169 / 0.66;
        const double C4016 =
            C3955 * (C3955 - 1) * xc_math::pow(C3954, C3955 - 2) * xc_math::pow(C3982, 2);
        const double C4017 =
            C3956 * (C3956 - 1) * xc_math::pow(C3954, C3956 - 2) * xc_math::pow(C3982, 2);
        const double C4018 = C3984 * C3984 * xc_math::sqrt(sigmaAa + SigmaGuard) * 2 * C3961 /
                                 xc_math::pow(C3961, 4) -
                             C4017 * xc_math::sqrt(sigmaAa + SigmaGuard) / xc_math::pow(C3961, 2);
        const double C4019 = 2 * xc_math::pow(C3985, 2) + 2 * C3962 * C4018;
        const double C4020 = 0.0084 * C4019;
        const double C4021 = C4019;
        const double C4022 = (C4018 + C4021 / (2 * xc_math::sqrt(C3967))) -
                             xc_math::pow(C3988, 2) /
                                 (xc_math::sqrt(C3967) * xc_math::pow(2 * xc_math::sqrt(C3967), 2));
        const double C4023 = C4022 / C3969 - xc_math::pow(C3989, 2) / xc_math::pow(C3969, 2);
        const double C4024 = C3958 * C4023;
        const double C4025 =
            ((C4024 / C3961 + ((-C3991) / xc_math::pow(C3961, 2) -
                               (-C3984 * C3971 * 2 * C3961) / xc_math::pow(C3961, 4)) *
                                  C3984) -
             C4017 * C3971 / xc_math::pow(C3961, 2)) -
            C3991 * C3984 / xc_math::pow(C3961, 2);
        const double C4026 = C4025;
        const double C4027 =
            ((C4020 / C3973 + ((-C3987) / xc_math::pow(C3973, 2) -
                               (-C3993 * C3966 * 2 * C3973) / xc_math::pow(C3973, 4)) *
                                  C3993) -
             C4026 * C3966 / xc_math::pow(C3973, 2)) -
            C3987 * C3993 / xc_math::pow(C3973, 2);
        const double C4028 = C4027;
        const double C4029 = C3995 * C3995 * C3953 * 2 * C3975 / xc_math::pow(C3975, 4) -
                             C4028 * C3953 / xc_math::pow(C3975, 2);
        const double C4030 =
            ((C4029 * C3960 + C3983 * C3996) / (2 * xc_math::sqrt(C3976)) +
             (C3983 / (2 * xc_math::sqrt(C3976)) -
              C3996 * C3960 / (xc_math::sqrt(C3976) * xc_math::pow(2 * xc_math::sqrt(C3976), 2))) *
                 C3996) +
            xc_math::sqrt(C3976) * C4016;
        const double C4031 = 2. * C4030;
        const double C4032 = C4031 / 0.66;
        const double C4033 = (xc_math::pow(C3980, 2) / 9. - xc_math::pow(C3980, 4) / 60.) +
                             xc_math::pow(C3980, 6) / 420.;
        const double C4034 =
            (C4033 - xc_math::pow(C3980, 8) / 3240.) + xc_math::pow(C3980, 10) / 27720.;
        const double C4035 =
            (C4034 - xc_math::pow(C3980, 12) / 262080.) + xc_math::pow(C3980, 14) / 2721600.;
        const double C4036 =
            (C4035 - xc_math::pow(C3980, 16) / 30844800.) + xc_math::pow(C3980, 18) / 379209600.;
        const double C4037 = (C4036 - xc_math::pow(C3980, 20) / 5029516800.) +
                             xc_math::pow(C3980, 22) / 71610739200.;
        const double C4038 = (C4037 - xc_math::pow(C3980, 24) / 1089728640000.) * C3956 *
                             xc_math::pow(rhoA, C3956 - 1) * 0.0042 * C3965;
        const double C4039 = (xc_math::pow(C3980, 2) / 9. - xc_math::pow(C3980, 4) / 60.) +
                             xc_math::pow(C3980, 6) / 420.;
        const double C4040 =
            (C4039 - xc_math::pow(C3980, 8) / 3240.) + xc_math::pow(C3980, 10) / 27720.;
        const double C4041 =
            (C4040 - xc_math::pow(C3980, 12) / 262080.) + xc_math::pow(C3980, 14) / 2721600.;
        const double C4042 =
            (C4041 - xc_math::pow(C3980, 16) / 30844800.) + xc_math::pow(C3980, 18) / 379209600.;
        const double C4043 = (C4042 - xc_math::pow(C3980, 20) / 5029516800.) +
                             xc_math::pow(C3980, 22) / 71610739200.;
        const double C4044 = (C4043 - xc_math::pow(C3980, 24) / 1089728640000.) * 0.0042 * C3956 *
                             xc_math::pow(rhoA, C3956 - 1);
        const double C4045 = C3956 * (C3956 - 1) * xc_math::pow(rhoA, C3956 - 2) *
                             (C3964 / 2. + 0.0042 * C3965 / C3973);
        const double C4046 = (xc_math::pow(C3980, 2) / 9. - xc_math::pow(C3980, 4) / 60.) +
                             xc_math::pow(C3980, 6) / 420.;
        const double C4047 =
            (C4046 - xc_math::pow(C3980, 8) / 3240.) + xc_math::pow(C3980, 10) / 27720.;
        const double C4048 =
            (C4047 - xc_math::pow(C3980, 12) / 262080.) + xc_math::pow(C3980, 14) / 2721600.;
        const double C4049 =
            (C4048 - xc_math::pow(C3980, 16) / 30844800.) + xc_math::pow(C3980, 18) / 379209600.;
        const double C4050 = (C4049 - xc_math::pow(C3980, 20) / 5029516800.) +
                             xc_math::pow(C3980, 22) / 71610739200.;
        const double C4052 =
            C3956 * xc_math::pow(rhoA, C3956 - 1) * (C3964 / 2. + 0.0042 * C3965 / C3973);
        const double C4053 =
            (2 * C3980 / 9. - 4 * xc_math::pow(C3980, 3) / 60.) + 6 * xc_math::pow(C3980, 5) / 420.;
        const double C4054 =
            (C4053 - 8 * xc_math::pow(C3980, 7) / 3240.) + 10 * xc_math::pow(C3980, 9) / 27720.;
        const double C4055 = (C4054 - 12 * xc_math::pow(C3980, 11) / 262080.) +
                             14 * xc_math::pow(C3980, 13) / 2721600.;
        const double C4056 = (C4055 - 16 * xc_math::pow(C3980, 15) / 30844800.) +
                             18 * xc_math::pow(C3980, 17) / 379209600.;
        const double C4057 = (C4056 - 20 * xc_math::pow(C3980, 19) / 5029516800.) +
                             22 * xc_math::pow(C3980, 21) / 71610739200.;
        const double C4058 = C4052 * (C4057 - 24 * xc_math::pow(C3980, 23) / 1089728640000.);
        const double C4060 = (xc_math::pow(C3980, 2) / 9. - xc_math::pow(C3980, 4) / 60.) +
                             xc_math::pow(C3980, 6) / 420.;
        const double C4061 =
            (C4060 - xc_math::pow(C3980, 8) / 3240.) + xc_math::pow(C3980, 10) / 27720.;
        const double C4062 =
            (C4061 - xc_math::pow(C3980, 12) / 262080.) + xc_math::pow(C3980, 14) / 2721600.;
        const double C4063 =
            (C4062 - xc_math::pow(C3980, 16) / 30844800.) + xc_math::pow(C3980, 18) / 379209600.;
        const double C4064 = (C4063 - xc_math::pow(C3980, 20) / 5029516800.) +
                             xc_math::pow(C3980, 22) / 71610739200.;
        const double C4065 = (C4064 - xc_math::pow(C3980, 24) / 1089728640000.) *
                             xc_math::pow(rhoA, C3956) * 0.0042 * C3965;
        const double C4066 =
            (2 * C3980 / 9. - 4 * xc_math::pow(C3980, 3) / 60.) + 6 * xc_math::pow(C3980, 5) / 420.;
        const double C4067 =
            (C4066 - 8 * xc_math::pow(C3980, 7) / 3240.) + 10 * xc_math::pow(C3980, 9) / 27720.;
        const double C4068 = (C4067 - 12 * xc_math::pow(C3980, 11) / 262080.) +
                             14 * xc_math::pow(C3980, 13) / 2721600.;
        const double C4069 = (C4068 - 16 * xc_math::pow(C3980, 15) / 30844800.) +
                             18 * xc_math::pow(C3980, 17) / 379209600.;
        const double C4070 = (C4069 - 20 * xc_math::pow(C3980, 19) / 5029516800.) +
                             22 * xc_math::pow(C3980, 21) / 71610739200.;
        const double C4071 = (C4070 - 24 * xc_math::pow(C3980, 23) / 1089728640000.) *
                             xc_math::pow(rhoA, C3956) * 0.0042 * C3965;
        const double C4072 =
            (2 * C3980 / 9. - 4 * xc_math::pow(C3980, 3) / 60.) + 6 * xc_math::pow(C3980, 5) / 420.;
        const double C4073 =
            (C4072 - 8 * xc_math::pow(C3980, 7) / 3240.) + 10 * xc_math::pow(C3980, 9) / 27720.;
        const double C4074 = (C4073 - 12 * xc_math::pow(C3980, 11) / 262080.) +
                             14 * xc_math::pow(C3980, 13) / 2721600.;
        const double C4075 = (C4074 - 16 * xc_math::pow(C3980, 15) / 30844800.) +
                             18 * xc_math::pow(C3980, 17) / 379209600.;
        const double C4076 = (C4075 - 20 * xc_math::pow(C3980, 19) / 5029516800.) +
                             22 * xc_math::pow(C3980, 21) / 71610739200.;
        const double C4077 = (C4076 - 24 * xc_math::pow(C3980, 23) / 1089728640000.) * 0.0042 *
                             xc_math::pow(rhoA, C3956);
        const double C4078 =
            C3956 * xc_math::pow(rhoA, C3956 - 1) * (C3964 / 2. + 0.0042 * C3965 / C3973);
        const double C4079 =
            (2 * C3980 / 9. - 4 * xc_math::pow(C3980, 3) / 60.) + 6 * xc_math::pow(C3980, 5) / 420.;
        const double C4080 =
            (C4079 - 8 * xc_math::pow(C3980, 7) / 3240.) + 10 * xc_math::pow(C3980, 9) / 27720.;
        const double C4081 = (C4080 - 12 * xc_math::pow(C3980, 11) / 262080.) +
                             14 * xc_math::pow(C3980, 13) / 2721600.;
        const double C4082 = (C4081 - 16 * xc_math::pow(C3980, 15) / 30844800.) +
                             18 * xc_math::pow(C3980, 17) / 379209600.;
        const double C4083 = (C4082 - 20 * xc_math::pow(C3980, 19) / 5029516800.) +
                             22 * xc_math::pow(C3980, 21) / 71610739200.;
        const double C4084 = C4078 * (C4083 - 24 * xc_math::pow(C3980, 23) / 1089728640000.);
        const double C4085 =
            C3993 * C4071 / xc_math::pow(C3973, 2) - (C3986 * C4077 / C3973 + C4084);
        const double C4086 = xc_math::pow(rhoA, C3956) * (C3964 / 2. + 0.0042 * C3965 / C3973);
        const double C4087 =
            (2 / 9. - 12 * xc_math::pow(C3980, 2) / 60.) + 30 * xc_math::pow(C3980, 4) / 420.;
        const double C4088 =
            (C4087 - 56 * xc_math::pow(C3980, 6) / 3240.) + 90 * xc_math::pow(C3980, 8) / 27720.;
        const double C4089 = (C4088 - 132 * xc_math::pow(C3980, 10) / 262080.) +
                             182 * xc_math::pow(C3980, 12) / 2721600.;
        const double C4090 = (C4089 - 240 * xc_math::pow(C3980, 14) / 30844800.) +
                             306 * xc_math::pow(C3980, 16) / 379209600.;
        const double C4091 = (C4090 - 380 * xc_math::pow(C3980, 18) / 5029516800.) +
                             462 * xc_math::pow(C3980, 20) / 71610739200.;
        const double C4092 = C4086 * (C4091 - 552 * xc_math::pow(C3980, 22) / 1089728640000.);
        const double C4094 = (xc_math::pow(C3980, 2) / 9. - xc_math::pow(C3980, 4) / 60.) +
                             xc_math::pow(C3980, 6) / 420.;
        const double C4095 =
            (C4094 - xc_math::pow(C3980, 8) / 3240.) + xc_math::pow(C3980, 10) / 27720.;
        const double C4096 =
            (C4095 - xc_math::pow(C3980, 12) / 262080.) + xc_math::pow(C3980, 14) / 2721600.;
        const double C4097 =
            (C4096 - xc_math::pow(C3980, 16) / 30844800.) + xc_math::pow(C3980, 18) / 379209600.;
        const double C4098 = (C4097 - xc_math::pow(C3980, 20) / 5029516800.) +
                             xc_math::pow(C3980, 22) / 71610739200.;
        const double C4099 =
            (C4098 - xc_math::pow(C3980, 24) / 1089728640000.) * 0.0042 * xc_math::pow(rhoA, C3956);
        const double C4100 = (xc_math::pow(C3980, 2) / 9. - xc_math::pow(C3980, 4) / 60.) +
                             xc_math::pow(C3980, 6) / 420.;
        const double C4101 =
            (C4100 - xc_math::pow(C3980, 8) / 3240.) + xc_math::pow(C3980, 10) / 27720.;
        const double C4102 =
            (C4101 - xc_math::pow(C3980, 12) / 262080.) + xc_math::pow(C3980, 14) / 2721600.;
        const double C4103 =
            (C4102 - xc_math::pow(C3980, 16) / 30844800.) + xc_math::pow(C3980, 18) / 379209600.;
        const double C4104 = (C4103 - xc_math::pow(C3980, 20) / 5029516800.) +
                             xc_math::pow(C3980, 22) / 71610739200.;
        const double C4105 = (C4104 - xc_math::pow(C3980, 24) / 1089728640000.) * 0.0042 * C3956 *
                             xc_math::pow(rhoA, C3956 - 1);
        const double C4106 =
            (2 * C3980 / 9. - 4 * xc_math::pow(C3980, 3) / 60.) + 6 * xc_math::pow(C3980, 5) / 420.;
        const double C4107 =
            (C4106 - 8 * xc_math::pow(C3980, 7) / 3240.) + 10 * xc_math::pow(C3980, 9) / 27720.;
        const double C4108 = (C4107 - 12 * xc_math::pow(C3980, 11) / 262080.) +
                             14 * xc_math::pow(C3980, 13) / 2721600.;
        const double C4109 = (C4108 - 16 * xc_math::pow(C3980, 15) / 30844800.) +
                             18 * xc_math::pow(C3980, 17) / 379209600.;
        const double C4110 = (C4109 - 20 * xc_math::pow(C3980, 19) / 5029516800.) +
                             22 * xc_math::pow(C3980, 21) / 71610739200.;
        const double C4111 = (C4110 - 24 * xc_math::pow(C3980, 23) / 1089728640000.) * 0.0042 *
                             xc_math::pow(rhoA, C3956);
        const double C4112 =
            (C3993 * C4099 / xc_math::pow(C3973, 2) - C4105 / C3973) - C3999 * C4111 / C3973;
        const double C4113 = (xc_math::pow(C3980, 2) / 9. - xc_math::pow(C3980, 4) / 60.) +
                             xc_math::pow(C3980, 6) / 420.;
        const double C4114 =
            (C4113 - xc_math::pow(C3980, 8) / 3240.) + xc_math::pow(C3980, 10) / 27720.;
        const double C4115 =
            (C4114 - xc_math::pow(C3980, 12) / 262080.) + xc_math::pow(C3980, 14) / 2721600.;
        const double C4116 =
            (C4115 - xc_math::pow(C3980, 16) / 30844800.) + xc_math::pow(C3980, 18) / 379209600.;
        const double C4117 = (C4116 - xc_math::pow(C3980, 20) / 5029516800.) +
                             xc_math::pow(C3980, 22) / 71610739200.;
        const double C4118 = (C4117 - xc_math::pow(C3980, 24) / 1089728640000.) *
                             xc_math::pow(rhoA, C3956) * 0.0042 * C3965;
        const double C4119 = (-C3993 * C4118 * 2 * C3973) / xc_math::pow(C3973, 4);
        const double C4120 = (xc_math::pow(C3980, 2) / 9. - xc_math::pow(C3980, 4) / 60.) +
                             xc_math::pow(C3980, 6) / 420.;
        const double C4121 =
            (C4120 - xc_math::pow(C3980, 8) / 3240.) + xc_math::pow(C3980, 10) / 27720.;
        const double C4122 =
            (C4121 - xc_math::pow(C3980, 12) / 262080.) + xc_math::pow(C3980, 14) / 2721600.;
        const double C4123 =
            (C4122 - xc_math::pow(C3980, 16) / 30844800.) + xc_math::pow(C3980, 18) / 379209600.;
        const double C4124 = (C4123 - xc_math::pow(C3980, 20) / 5029516800.) +
                             xc_math::pow(C3980, 22) / 71610739200.;
        const double C4125 = (C4124 - xc_math::pow(C3980, 24) / 1089728640000.) * C3956 *
                             xc_math::pow(rhoA, C3956 - 1) * 0.0042 * C3965;
        const double C4126 = (xc_math::pow(C3980, 2) / 9. - xc_math::pow(C3980, 4) / 60.) +
                             xc_math::pow(C3980, 6) / 420.;
        const double C4127 =
            (C4126 - xc_math::pow(C3980, 8) / 3240.) + xc_math::pow(C3980, 10) / 27720.;
        const double C4128 =
            (C4127 - xc_math::pow(C3980, 12) / 262080.) + xc_math::pow(C3980, 14) / 2721600.;
        const double C4129 =
            (C4128 - xc_math::pow(C3980, 16) / 30844800.) + xc_math::pow(C3980, 18) / 379209600.;
        const double C4130 = (C4129 - xc_math::pow(C3980, 20) / 5029516800.) +
                             xc_math::pow(C3980, 22) / 71610739200.;
        const double C4131 =
            (C4130 - xc_math::pow(C3980, 24) / 1089728640000.) * 0.0042 * xc_math::pow(rhoA, C3956);
        const double C4132 =
            (-C4125) / xc_math::pow(C3973, 2) - C3986 * C4131 / xc_math::pow(C3973, 2);
        const double C4133 =
            (2 * C3980 / 9. - 4 * xc_math::pow(C3980, 3) / 60.) + 6 * xc_math::pow(C3980, 5) / 420.;
        const double C4134 =
            (C4133 - 8 * xc_math::pow(C3980, 7) / 3240.) + 10 * xc_math::pow(C3980, 9) / 27720.;
        const double C4135 = (C4134 - 12 * xc_math::pow(C3980, 11) / 262080.) +
                             14 * xc_math::pow(C3980, 13) / 2721600.;
        const double C4136 = (C4135 - 16 * xc_math::pow(C3980, 15) / 30844800.) +
                             18 * xc_math::pow(C3980, 17) / 379209600.;
        const double C4137 = (C4136 - 20 * xc_math::pow(C3980, 19) / 5029516800.) +
                             22 * xc_math::pow(C3980, 21) / 71610739200.;
        const double C4138 = (C4137 - 24 * xc_math::pow(C3980, 23) / 1089728640000.) *
                             xc_math::pow(rhoA, C3956) * 0.0042 * C3965;
        const double C4139 = (C4119 - C4132) - (-C3999 * C4138) / xc_math::pow(C3973, 2);
        const double C4140 = (xc_math::pow(C3980, 2) / 9. - xc_math::pow(C3980, 4) / 60.) +
                             xc_math::pow(C3980, 6) / 420.;
        const double C4141 =
            (C4140 - xc_math::pow(C3980, 8) / 3240.) + xc_math::pow(C3980, 10) / 27720.;
        const double C4142 =
            (C4141 - xc_math::pow(C3980, 12) / 262080.) + xc_math::pow(C3980, 14) / 2721600.;
        const double C4143 =
            (C4142 - xc_math::pow(C3980, 16) / 30844800.) + xc_math::pow(C3980, 18) / 379209600.;
        const double C4144 = (C4143 - xc_math::pow(C3980, 20) / 5029516800.) +
                             xc_math::pow(C3980, 22) / 71610739200.;
        const double C4145 =
            (C4144 - xc_math::pow(C3980, 24) / 1089728640000.) * 0.0042 * xc_math::pow(rhoA, C3956);
        const double C4147 = xc_math::pow(rhoA, C3956) * (C3964 / 2. + 0.0042 * C3965 / C3973);
        const double C4148 =
            (2 * C3980 / 9. - 4 * xc_math::pow(C3980, 3) / 60.) + 6 * xc_math::pow(C3980, 5) / 420.;
        const double C4149 =
            (C4148 - 8 * xc_math::pow(C3980, 7) / 3240.) + 10 * xc_math::pow(C3980, 9) / 27720.;
        const double C4150 = (C4149 - 12 * xc_math::pow(C3980, 11) / 262080.) +
                             14 * xc_math::pow(C3980, 13) / 2721600.;
        const double C4151 = (C4150 - 16 * xc_math::pow(C3980, 15) / 30844800.) +
                             18 * xc_math::pow(C3980, 17) / 379209600.;
        const double C4152 = (C4151 - 20 * xc_math::pow(C3980, 19) / 5029516800.) +
                             22 * xc_math::pow(C3980, 21) / 71610739200.;
        const double C4153 = C4147 * (C4152 - 24 * xc_math::pow(C3980, 23) / 1089728640000.);
        const double C4188 = C3955 * (C3955 - 1) * (C3955 - 2) * xc_math::pow(C3954, C3955 - 3) *
                             xc_math::pow(C3982, 2) * C3982;
        const double C4189 = C3956 * (C3956 - 1) * (C3956 - 2) * xc_math::pow(C3954, C3956 - 3) *
                             xc_math::pow(C3982, 2) * C3982;
        const double C4190 =
            (C4155 *
                 (C3984 * xc_math::sqrt(sigmaAa + SigmaGuard) * 2 * C3961 +
                  C3984 * xc_math::sqrt(sigmaAa + SigmaGuard) * 2 * C3961) /
                 xc_math::pow(C3961, 4) +
             ((xc_math::pow(C3961, 4) * C3984 * 2 * C3984 * xc_math::sqrt(sigmaAa + SigmaGuard) -
               C3984 * C3984 * xc_math::sqrt(sigmaAa + SigmaGuard) * 2 * C3961 * 4 *
                   xc_math::pow(C3961, 3)) /
                  xc_math::pow(C3961, 8) -
              (-C4017 * xc_math::sqrt(sigmaAa + SigmaGuard) * 2 * C3961) / xc_math::pow(C3961, 4)) *
                 C3984) -
            C4189 * xc_math::sqrt(sigmaAa + SigmaGuard) / xc_math::pow(C3961, 2);
        const double C4191 = (4 * C3985 * C4156 + 2 * C4018 * C3985) + 2 * C3962 * C4190;
        const double C4192 = 0.0084 * C4191;
        const double C4193 = C4191;
        const double C4194 =
            ((C4190 + C4193 / (2 * xc_math::sqrt(C3967))) +
             ((-C4021 / xc_math::sqrt(C3967)) / xc_math::pow(2 * xc_math::sqrt(C3967), 2) -
              (-xc_math::pow(C3988, 2) *
               (4 * C3967 / xc_math::sqrt(C3967) +
                xc_math::pow(2 * xc_math::sqrt(C3967), 2) / (2 * xc_math::sqrt(C3967)))) /
                  xc_math::pow(xc_math::sqrt(C3967) * xc_math::pow(2 * xc_math::sqrt(C3967), 2),
                               2)) *
                 C3988) -
            C4159 * 2 * C3988 / (xc_math::sqrt(C3967) * xc_math::pow(2 * xc_math::sqrt(C3967), 2));
        const double C4195 =
            (C4194 / C3969 + ((-C4022) / xc_math::pow(C3969, 2) -
                              (-xc_math::pow(C3989, 2) * 2 * C3969) / xc_math::pow(C3969, 4)) *
                                 C3989) -
            C4160 * 2 * C3989 / xc_math::pow(C3969, 2);
        const double C4196 = C3958 * C4195;
        const double C4197 =
            ((((C4196 / C3961 + ((((C3991 * 2 * C3961 / xc_math::pow(C3961, 4) -
                                    (C3984 * C3971 * 2 * C3961 * 4 * xc_math::pow(C3961, 3) -
                                     xc_math::pow(C3961, 4) * 2 * C3984 * C3971) /
                                        xc_math::pow(C3961, 8)) *
                                       C3984 -
                                   C4024 / xc_math::pow(C3961, 2)) -
                                  (-C4017 * C3971 * 2 * C3961) / xc_math::pow(C3961, 4)) -
                                 (-C3991 * C3984 * 2 * C3961) / xc_math::pow(C3961, 4)) *
                                    C3984) +
               ((-C3984) / xc_math::pow(C3961, 2) - C3984 / xc_math::pow(C3961, 2)) * C4162) +
              ((((-C3991) / xc_math::pow(C3961, 2) -
                 (-C3984 * C3971 * 2 * C3961) / xc_math::pow(C3961, 4)) +
                C3984 * C3971 * 2 * C3961 / xc_math::pow(C3961, 4)) -
               C3991 / xc_math::pow(C3961, 2)) *
                  C4155) +
             (2 * C3961 * xc_math::pow(C3984, 2) / xc_math::pow(C3961, 4) -
              C4017 / xc_math::pow(C3961, 2)) *
                 C3991) -
            C4189 * C3971 / xc_math::pow(C3961, 2);
        const double C4198 = C4197;
        const double C4199 =
            ((((C4192 / C3973 + ((((C3987 * 2 * C3973 / xc_math::pow(C3973, 4) -
                                    (C3993 * C3966 * 2 * C3973 * 4 * xc_math::pow(C3973, 3) -
                                     xc_math::pow(C3973, 4) * 2 * C3993 * C3966) /
                                        xc_math::pow(C3973, 8)) *
                                       C3993 -
                                   C4020 / xc_math::pow(C3973, 2)) -
                                  (-C4026 * C3966 * 2 * C3973) / xc_math::pow(C3973, 4)) -
                                 (-C3987 * C3993 * 2 * C3973) / xc_math::pow(C3973, 4)) *
                                    C3993) +
               ((-C3993) / xc_math::pow(C3973, 2) - C3993 / xc_math::pow(C3973, 2)) * C4158) +
              ((((-C3987) / xc_math::pow(C3973, 2) -
                 (-C3993 * C3966 * 2 * C3973) / xc_math::pow(C3973, 4)) +
                C3993 * C3966 * 2 * C3973 / xc_math::pow(C3973, 4)) -
               C3987 / xc_math::pow(C3973, 2)) *
                  C4164) +
             (2 * C3973 * xc_math::pow(C3993, 2) / xc_math::pow(C3973, 4) -
              C4026 / xc_math::pow(C3973, 2)) *
                 C3987) -
            C4198 * C3966 / xc_math::pow(C3973, 2);
        const double C4200 = C4199;
        const double C4201 = (C4166 * (C3995 * C3953 * 2 * C3975 + C3995 * C3953 * 2 * C3975) /
                                  xc_math::pow(C3975, 4) +
                              ((xc_math::pow(C3975, 4) * C3995 * 2 * C3995 * C3953 -
                                C3995 * C3995 * C3953 * 2 * C3975 * 4 * xc_math::pow(C3975, 3)) /
                                   xc_math::pow(C3975, 8) -
                               (-C4028 * C3953 * 2 * C3975) / xc_math::pow(C3975, 4)) *
                                  C3995) -
                             C4200 * C3953 / xc_math::pow(C3975, 2);
        const double C4202 =
            ((((C4201 * C3960 / (2 * xc_math::sqrt(C3976)) +
                (C4029 / (2 * xc_math::sqrt(C3976)) -
                 xc_math::pow(C3996, 2) /
                     (xc_math::sqrt(C3976) * xc_math::pow(2 * xc_math::sqrt(C3976), 2))) *
                    C3983) +
               C4154 * C3996 / xc_math::sqrt(C3976)) +
              (C3983 / (2 * xc_math::sqrt(C3976)) +
               ((C3983 / (2 * xc_math::sqrt(C3976)) -
                 C3996 * C3960 /
                     (xc_math::sqrt(C3976) * xc_math::pow(2 * xc_math::sqrt(C3976), 2))) -
                C3996 * C3960 /
                    (xc_math::sqrt(C3976) * xc_math::pow(2 * xc_math::sqrt(C3976), 2)))) *
                  C4167) +
             ((((-C3983 / xc_math::sqrt(C3976)) / xc_math::pow(2 * xc_math::sqrt(C3976), 2) -
                (-C3996 * C3960 *
                 (4 * C3976 / xc_math::sqrt(C3976) +
                  xc_math::pow(2 * xc_math::sqrt(C3976), 2) / (2 * xc_math::sqrt(C3976)))) /
                    xc_math::pow(xc_math::sqrt(C3976) * xc_math::pow(2 * xc_math::sqrt(C3976), 2),
                                 2)) *
                   C3996 -
               (C4029 * C3960 + C3983 * C3996) /
                   (xc_math::sqrt(C3976) * xc_math::pow(2 * xc_math::sqrt(C3976), 2))) +
              C4016 / (2 * xc_math::sqrt(C3976))) *
                 C3996) +
            xc_math::sqrt(C3976) * C4188;
        const double C4203 = 2. * C4202;
        const double C4204 = C4203 / 0.66;
        const double C4205 = ((2 * C3980 / 9. - 4 * xc_math::pow(C3980, 3) / 60.) +
                              6 * xc_math::pow(C3980, 5) / 420.) *
                             C3999;
        const double C4206 =
            C4205 +
            (10 * xc_math::pow(C3980, 9) / 27720. - 8 * xc_math::pow(C3980, 7) / 3240.) * C3999;
        const double C4207 = C4206 + (14 * xc_math::pow(C3980, 13) / 2721600. -
                                      12 * xc_math::pow(C3980, 11) / 262080.) *
                                         C3999;
        const double C4208 = C4207 + (18 * xc_math::pow(C3980, 17) / 379209600. -
                                      16 * xc_math::pow(C3980, 15) / 30844800.) *
                                         C3999;
        const double C4209 = C4208 + (22 * xc_math::pow(C3980, 21) / 71610739200. -
                                      20 * xc_math::pow(C3980, 19) / 5029516800.) *
                                         C3999;
        const double C4210 = (((C4037 - xc_math::pow(C3980, 24) / 1089728640000.) * C3956 *
                                   (C3956 - 1) * xc_math::pow(rhoA, C3956 - 2) * 0.0042 * C3965 +
                               C3956 * xc_math::pow(rhoA, C3956 - 1) * 0.0042 * C3965 * C4209) -
                              C3999 * C3956 * xc_math::pow(rhoA, C3956 - 1) * 0.0042 * C3965 * 24 *
                                  xc_math::pow(C3980, 23) / 1089728640000.) +
                             (C4037 - xc_math::pow(C3980, 24) / 1089728640000.) * 0.0042 * C3956 *
                                 xc_math::pow(rhoA, C3956 - 1) * C3986;
        const double C4211 = ((2 * C3980 / 9. - 4 * xc_math::pow(C3980, 3) / 60.) +
                              6 * xc_math::pow(C3980, 5) / 420.) *
                             C3999;
        const double C4212 =
            C4211 +
            (10 * xc_math::pow(C3980, 9) / 27720. - 8 * xc_math::pow(C3980, 7) / 3240.) * C3999;
        const double C4213 = C4212 + (14 * xc_math::pow(C3980, 13) / 2721600. -
                                      12 * xc_math::pow(C3980, 11) / 262080.) *
                                         C3999;
        const double C4214 = C4213 + (18 * xc_math::pow(C3980, 17) / 379209600. -
                                      16 * xc_math::pow(C3980, 15) / 30844800.) *
                                         C3999;
        const double C4215 = C4214 + (22 * xc_math::pow(C3980, 21) / 71610739200. -
                                      20 * xc_math::pow(C3980, 19) / 5029516800.) *
                                         C3999;
        const double C4216 = ((C4043 - xc_math::pow(C3980, 24) / 1089728640000.) * 0.0042 * C3956 *
                                  (C3956 - 1) * xc_math::pow(rhoA, C3956 - 2) +
                              0.0042 * C3956 * xc_math::pow(rhoA, C3956 - 1) * C4215) -
                             C3999 * 0.0042 * C3956 * xc_math::pow(rhoA, C3956 - 1) * 24 *
                                 xc_math::pow(C3980, 23) / 1089728640000.;
        const double C4217 =
            (C3956 * (C3956 - 1) * (C3956 - 2) * xc_math::pow(rhoA, C3956 - 3) *
                 (C3964 / 2. + 0.0042 * C3965 / C3973) +
             C3986 * 0.0042 * C3956 * (C3956 - 1) * xc_math::pow(rhoA, C3956 - 2) / C3973) -
            C3993 * C3956 * (C3956 - 1) * xc_math::pow(rhoA, C3956 - 2) * 0.0042 * C3965 /
                xc_math::pow(C3973, 2);
        const double C4218 = ((2 * C3980 / 9. - 4 * xc_math::pow(C3980, 3) / 60.) +
                              6 * xc_math::pow(C3980, 5) / 420.) *
                             C3999;
        const double C4219 =
            C4218 +
            (10 * xc_math::pow(C3980, 9) / 27720. - 8 * xc_math::pow(C3980, 7) / 3240.) * C3999;
        const double C4220 = C4219 + (14 * xc_math::pow(C3980, 13) / 2721600. -
                                      12 * xc_math::pow(C3980, 11) / 262080.) *
                                         C3999;
        const double C4221 = C4220 + (18 * xc_math::pow(C3980, 17) / 379209600. -
                                      16 * xc_math::pow(C3980, 15) / 30844800.) *
                                         C3999;
        const double C4222 = C4221 + (22 * xc_math::pow(C3980, 21) / 71610739200. -
                                      20 * xc_math::pow(C3980, 19) / 5029516800.) *
                                         C3999;
        const double C4223 = ((((C4157 * C4044 + C4216 * C3986) / C3973 -
                                C3993 * C3986 * C4044 / xc_math::pow(C3973, 2)) +
                               (C4050 - xc_math::pow(C3980, 24) / 1089728640000.) * C4217) +
                              C4045 * C4222) -
                             C3999 * C4045 * 24 * xc_math::pow(C3980, 23) / 1089728640000.;
        const double C4224 =
            (C3956 * (C3956 - 1) * xc_math::pow(rhoA, C3956 - 2) *
                 (C3964 / 2. + 0.0042 * C3965 / C3973) +
             C3986 * 0.0042 * C3956 * xc_math::pow(rhoA, C3956 - 1) / C3973) -
            C3993 * C3956 * xc_math::pow(rhoA, C3956 - 1) * 0.0042 * C3965 / xc_math::pow(C3973, 2);
        const double C4225 =
            ((2 / 9. - 12 * xc_math::pow(C3980, 2) / 60.) + 30 * xc_math::pow(C3980, 4) / 420.) *
            C3999;
        const double C4226 =
            C4225 +
            (90 * xc_math::pow(C3980, 8) / 27720. - 56 * xc_math::pow(C3980, 6) / 3240.) * C3999;
        const double C4227 = C4226 + (182 * xc_math::pow(C3980, 12) / 2721600. -
                                      132 * xc_math::pow(C3980, 10) / 262080.) *
                                         C3999;
        const double C4228 = C4227 + (306 * xc_math::pow(C3980, 16) / 379209600. -
                                      240 * xc_math::pow(C3980, 14) / 30844800.) *
                                         C3999;
        const double C4229 = C4228 + (462 * xc_math::pow(C3980, 20) / 71610739200. -
                                      380 * xc_math::pow(C3980, 18) / 5029516800.) *
                                         C3999;
        const double C4230 =
            ((C4057 - 24 * xc_math::pow(C3980, 23) / 1089728640000.) * C4224 + C4052 * C4229) -
            C3999 * C4052 * 552 * xc_math::pow(C3980, 22) / 1089728640000.;
        const double C4231 = ((((C4164 * C4038 + C4210 * C3993) / xc_math::pow(C3973, 2) -
                                C3993 * C3993 * C4038 * 2 * C3973 / xc_math::pow(C3973, 4)) -
                               C4223) -
                              C3999 * C4230) -
                             C4058 * C4170;
        const double C4232 = ((2 * C3980 / 9. - 4 * xc_math::pow(C3980, 3) / 60.) +
                              6 * xc_math::pow(C3980, 5) / 420.) *
                             C3999;
        const double C4233 =
            C4232 +
            (10 * xc_math::pow(C3980, 9) / 27720. - 8 * xc_math::pow(C3980, 7) / 3240.) * C3999;
        const double C4234 = C4233 + (14 * xc_math::pow(C3980, 13) / 2721600. -
                                      12 * xc_math::pow(C3980, 11) / 262080.) *
                                         C3999;
        const double C4235 = C4234 + (18 * xc_math::pow(C3980, 17) / 379209600. -
                                      16 * xc_math::pow(C3980, 15) / 30844800.) *
                                         C3999;
        const double C4236 = C4235 + (22 * xc_math::pow(C3980, 21) / 71610739200. -
                                      20 * xc_math::pow(C3980, 19) / 5029516800.) *
                                         C3999;
        const double C4237 = (((C4064 - xc_math::pow(C3980, 24) / 1089728640000.) * C3956 *
                                   xc_math::pow(rhoA, C3956 - 1) * 0.0042 * C3965 +
                               xc_math::pow(rhoA, C3956) * 0.0042 * C3965 * C4236) -
                              C3999 * xc_math::pow(rhoA, C3956) * 0.0042 * C3965 * 24 *
                                  xc_math::pow(C3980, 23) / 1089728640000.) +
                             (C4064 - xc_math::pow(C3980, 24) / 1089728640000.) * 0.0042 *
                                 xc_math::pow(rhoA, C3956) * C3986;
        const double C4238 =
            ((2 / 9. - 12 * xc_math::pow(C3980, 2) / 60.) + 30 * xc_math::pow(C3980, 4) / 420.) *
            C3999;
        const double C4239 =
            C4238 +
            (90 * xc_math::pow(C3980, 8) / 27720. - 56 * xc_math::pow(C3980, 6) / 3240.) * C3999;
        const double C4240 = C4239 + (182 * xc_math::pow(C3980, 12) / 2721600. -
                                      132 * xc_math::pow(C3980, 10) / 262080.) *
                                         C3999;
        const double C4241 = C4240 + (306 * xc_math::pow(C3980, 16) / 379209600. -
                                      240 * xc_math::pow(C3980, 14) / 30844800.) *
                                         C3999;
        const double C4242 = C4241 + (462 * xc_math::pow(C3980, 20) / 71610739200. -
                                      380 * xc_math::pow(C3980, 18) / 5029516800.) *
                                         C3999;
        const double C4243 = (((C4070 - 24 * xc_math::pow(C3980, 23) / 1089728640000.) * C3956 *
                                   xc_math::pow(rhoA, C3956 - 1) * 0.0042 * C3965 +
                               xc_math::pow(rhoA, C3956) * 0.0042 * C3965 * C4242) -
                              C3999 * xc_math::pow(rhoA, C3956) * 0.0042 * C3965 * 552 *
                                  xc_math::pow(C3980, 22) / 1089728640000.) +
                             (C4070 - 24 * xc_math::pow(C3980, 23) / 1089728640000.) * 0.0042 *
                                 xc_math::pow(rhoA, C3956) * C3986;
        const double C4244 =
            ((2 / 9. - 12 * xc_math::pow(C3980, 2) / 60.) + 30 * xc_math::pow(C3980, 4) / 420.) *
            C3999;
        const double C4245 =
            C4244 +
            (90 * xc_math::pow(C3980, 8) / 27720. - 56 * xc_math::pow(C3980, 6) / 3240.) * C3999;
        const double C4246 = C4245 + (182 * xc_math::pow(C3980, 12) / 2721600. -
                                      132 * xc_math::pow(C3980, 10) / 262080.) *
                                         C3999;
        const double C4247 = C4246 + (306 * xc_math::pow(C3980, 16) / 379209600. -
                                      240 * xc_math::pow(C3980, 14) / 30844800.) *
                                         C3999;
        const double C4248 = C4247 + (462 * xc_math::pow(C3980, 20) / 71610739200. -
                                      380 * xc_math::pow(C3980, 18) / 5029516800.) *
                                         C3999;
        const double C4249 = ((C4076 - 24 * xc_math::pow(C3980, 23) / 1089728640000.) * 0.0042 *
                                  C3956 * xc_math::pow(rhoA, C3956 - 1) +
                              0.0042 * xc_math::pow(rhoA, C3956) * C4248) -
                             C3999 * 0.0042 * xc_math::pow(rhoA, C3956) * 552 *
                                 xc_math::pow(C3980, 22) / 1089728640000.;
        const double C4250 =
            (C3956 * (C3956 - 1) * xc_math::pow(rhoA, C3956 - 2) *
                 (C3964 / 2. + 0.0042 * C3965 / C3973) +
             C3986 * 0.0042 * C3956 * xc_math::pow(rhoA, C3956 - 1) / C3973) -
            C3993 * C3956 * xc_math::pow(rhoA, C3956 - 1) * 0.0042 * C3965 / xc_math::pow(C3973, 2);
        const double C4251 =
            ((2 / 9. - 12 * xc_math::pow(C3980, 2) / 60.) + 30 * xc_math::pow(C3980, 4) / 420.) *
            C3999;
        const double C4252 =
            C4251 +
            (90 * xc_math::pow(C3980, 8) / 27720. - 56 * xc_math::pow(C3980, 6) / 3240.) * C3999;
        const double C4253 = C4252 + (182 * xc_math::pow(C3980, 12) / 2721600. -
                                      132 * xc_math::pow(C3980, 10) / 262080.) *
                                         C3999;
        const double C4254 = C4253 + (306 * xc_math::pow(C3980, 16) / 379209600. -
                                      240 * xc_math::pow(C3980, 14) / 30844800.) *
                                         C3999;
        const double C4255 = C4254 + (462 * xc_math::pow(C3980, 20) / 71610739200. -
                                      380 * xc_math::pow(C3980, 18) / 5029516800.) *
                                         C3999;
        const double C4256 =
            ((C4083 - 24 * xc_math::pow(C3980, 23) / 1089728640000.) * C4250 + C4078 * C4255) -
            C3999 * C4078 * 552 * xc_math::pow(C3980, 22) / 1089728640000.;
        const double C4257 = ((((C4164 * C4071 + C4243 * C3993) / xc_math::pow(C3973, 2) +
                                ((-C3993 * C4071 * 2 * C3973) / xc_math::pow(C3973, 4) -
                                 (-C3986 * C4077) / xc_math::pow(C3973, 2)) *
                                    C3993) -
                               C4157 * C4077 / C3973) -
                              C4249 * C3986 / C3973) -
                             C4256;
        const double C4258 =
            (C3956 * xc_math::pow(rhoA, C3956 - 1) * (C3964 / 2. + 0.0042 * C3965 / C3973) +
             C3986 * 0.0042 * xc_math::pow(rhoA, C3956) / C3973) -
            C3993 * xc_math::pow(rhoA, C3956) * 0.0042 * C3965 / xc_math::pow(C3973, 2);
        const double C4259 = (120 * xc_math::pow(C3980, 3) / 420. - 24 * C3980 / 60.) * C3999;
        const double C4260 =
            C4259 +
            (720 * xc_math::pow(C3980, 7) / 27720. - 336 * xc_math::pow(C3980, 5) / 3240.) * C3999;
        const double C4261 = C4260 + (2184 * xc_math::pow(C3980, 11) / 2721600. -
                                      1320 * xc_math::pow(C3980, 9) / 262080.) *
                                         C3999;
        const double C4262 = C4261 + (4896 * xc_math::pow(C3980, 15) / 379209600. -
                                      3360 * xc_math::pow(C3980, 13) / 30844800.) *
                                         C3999;
        const double C4263 = C4262 + (9240 * xc_math::pow(C3980, 19) / 71610739200. -
                                      6840 * xc_math::pow(C3980, 17) / 5029516800.) *
                                         C3999;
        const double C4264 =
            ((C4091 - 552 * xc_math::pow(C3980, 22) / 1089728640000.) * C4258 + C4086 * C4263) -
            C3999 * C4086 * 12144 * xc_math::pow(C3980, 21) / 1089728640000.;
        const double C4265 = (((((C4231 + C4198 * C4065 / xc_math::pow(C3973, 2)) +
                                 C4237 * C4026 / xc_math::pow(C3973, 2)) -
                                C3993 * C4026 * C4065 * 2 * C3973 / xc_math::pow(C3973, 4)) +
                               C3999 * C4257) -
                              xc_math::pow(C3999, 2) * C4264) +
                             ((C4085 - C4092 * C3999) - C4092 * C3999) * C4170;
        const double C4266 = ((2 * C3980 / 9. - 4 * xc_math::pow(C3980, 3) / 60.) +
                              6 * xc_math::pow(C3980, 5) / 420.) *
                             C3999;
        const double C4267 =
            C4266 +
            (10 * xc_math::pow(C3980, 9) / 27720. - 8 * xc_math::pow(C3980, 7) / 3240.) * C3999;
        const double C4268 = C4267 + (14 * xc_math::pow(C3980, 13) / 2721600. -
                                      12 * xc_math::pow(C3980, 11) / 262080.) *
                                         C3999;
        const double C4269 = C4268 + (18 * xc_math::pow(C3980, 17) / 379209600. -
                                      16 * xc_math::pow(C3980, 15) / 30844800.) *
                                         C3999;
        const double C4270 = C4269 + (22 * xc_math::pow(C3980, 21) / 71610739200. -
                                      20 * xc_math::pow(C3980, 19) / 5029516800.) *
                                         C3999;
        const double C4271 = ((C4098 - xc_math::pow(C3980, 24) / 1089728640000.) * 0.0042 * C3956 *
                                  xc_math::pow(rhoA, C3956 - 1) +
                              0.0042 * xc_math::pow(rhoA, C3956) * C4270) -
                             C3999 * 0.0042 * xc_math::pow(rhoA, C3956) * 24 *
                                 xc_math::pow(C3980, 23) / 1089728640000.;
        const double C4272 = ((2 * C3980 / 9. - 4 * xc_math::pow(C3980, 3) / 60.) +
                              6 * xc_math::pow(C3980, 5) / 420.) *
                             C3999;
        const double C4273 =
            C4272 +
            (10 * xc_math::pow(C3980, 9) / 27720. - 8 * xc_math::pow(C3980, 7) / 3240.) * C3999;
        const double C4274 = C4273 + (14 * xc_math::pow(C3980, 13) / 2721600. -
                                      12 * xc_math::pow(C3980, 11) / 262080.) *
                                         C3999;
        const double C4275 = C4274 + (18 * xc_math::pow(C3980, 17) / 379209600. -
                                      16 * xc_math::pow(C3980, 15) / 30844800.) *
                                         C3999;
        const double C4276 = C4275 + (22 * xc_math::pow(C3980, 21) / 71610739200. -
                                      20 * xc_math::pow(C3980, 19) / 5029516800.) *
                                         C3999;
        const double C4277 = ((C4104 - xc_math::pow(C3980, 24) / 1089728640000.) * 0.0042 * C3956 *
                                  (C3956 - 1) * xc_math::pow(rhoA, C3956 - 2) +
                              0.0042 * C3956 * xc_math::pow(rhoA, C3956 - 1) * C4276) -
                             C3999 * 0.0042 * C3956 * xc_math::pow(rhoA, C3956 - 1) * 24 *
                                 xc_math::pow(C3980, 23) / 1089728640000.;
        const double C4278 =
            ((2 / 9. - 12 * xc_math::pow(C3980, 2) / 60.) + 30 * xc_math::pow(C3980, 4) / 420.) *
            C3999;
        const double C4279 =
            C4278 +
            (90 * xc_math::pow(C3980, 8) / 27720. - 56 * xc_math::pow(C3980, 6) / 3240.) * C3999;
        const double C4280 = C4279 + (182 * xc_math::pow(C3980, 12) / 2721600. -
                                      132 * xc_math::pow(C3980, 10) / 262080.) *
                                         C3999;
        const double C4281 = C4280 + (306 * xc_math::pow(C3980, 16) / 379209600. -
                                      240 * xc_math::pow(C3980, 14) / 30844800.) *
                                         C3999;
        const double C4282 = C4281 + (462 * xc_math::pow(C3980, 20) / 71610739200. -
                                      380 * xc_math::pow(C3980, 18) / 5029516800.) *
                                         C3999;
        const double C4283 = ((C4110 - 24 * xc_math::pow(C3980, 23) / 1089728640000.) * 0.0042 *
                                  C3956 * xc_math::pow(rhoA, C3956 - 1) +
                              0.0042 * xc_math::pow(rhoA, C3956) * C4282) -
                             C3999 * 0.0042 * xc_math::pow(rhoA, C3956) * 552 *
                                 xc_math::pow(C3980, 22) / 1089728640000.;
        const double C4284 = ((((C4164 * C4099 + C4271 * C3993) / xc_math::pow(C3973, 2) +
                                (((-C3993 * C4099 * 2 * C3973) / xc_math::pow(C3973, 4) -
                                  (-C4105) / xc_math::pow(C3973, 2)) -
                                 (-C3999 * C4111) / xc_math::pow(C3973, 2)) *
                                    C3993) -
                               C4277 / C3973) -
                              C4170 * C4111 / C3973) -
                             C4283 * C3999 / C3973;
        const double C4285 = ((2 * C3980 / 9. - 4 * xc_math::pow(C3980, 3) / 60.) +
                              6 * xc_math::pow(C3980, 5) / 420.) *
                             C3999;
        const double C4286 =
            C4285 +
            (10 * xc_math::pow(C3980, 9) / 27720. - 8 * xc_math::pow(C3980, 7) / 3240.) * C3999;
        const double C4287 = C4286 + (14 * xc_math::pow(C3980, 13) / 2721600. -
                                      12 * xc_math::pow(C3980, 11) / 262080.) *
                                         C3999;
        const double C4288 = C4287 + (18 * xc_math::pow(C3980, 17) / 379209600. -
                                      16 * xc_math::pow(C3980, 15) / 30844800.) *
                                         C3999;
        const double C4289 = C4288 + (22 * xc_math::pow(C3980, 21) / 71610739200. -
                                      20 * xc_math::pow(C3980, 19) / 5029516800.) *
                                         C3999;
        const double C4290 = (((C4117 - xc_math::pow(C3980, 24) / 1089728640000.) * C3956 *
                                   xc_math::pow(rhoA, C3956 - 1) * 0.0042 * C3965 +
                               xc_math::pow(rhoA, C3956) * 0.0042 * C3965 * C4289) -
                              C3999 * xc_math::pow(rhoA, C3956) * 0.0042 * C3965 * 24 *
                                  xc_math::pow(C3980, 23) / 1089728640000.) +
                             (C4117 - xc_math::pow(C3980, 24) / 1089728640000.) * 0.0042 *
                                 xc_math::pow(rhoA, C3956) * C3986;
        const double C4291 = ((-C4290 * C3993 * 2 * C3973) / xc_math::pow(C3973, 4) -
                              C4164 * C4118 * 2 * C3973 / xc_math::pow(C3973, 4)) +
                             C3993 *
                                 (C3993 * C4118 * 2 * C3973 * 4 * xc_math::pow(C3973, 3) -
                                  xc_math::pow(C3973, 4) * 2 * C3993 * C4118) /
                                 xc_math::pow(C3973, 8);
        const double C4292 = ((2 * C3980 / 9. - 4 * xc_math::pow(C3980, 3) / 60.) +
                              6 * xc_math::pow(C3980, 5) / 420.) *
                             C3999;
        const double C4293 =
            C4292 +
            (10 * xc_math::pow(C3980, 9) / 27720. - 8 * xc_math::pow(C3980, 7) / 3240.) * C3999;
        const double C4294 = C4293 + (14 * xc_math::pow(C3980, 13) / 2721600. -
                                      12 * xc_math::pow(C3980, 11) / 262080.) *
                                         C3999;
        const double C4295 = C4294 + (18 * xc_math::pow(C3980, 17) / 379209600. -
                                      16 * xc_math::pow(C3980, 15) / 30844800.) *
                                         C3999;
        const double C4296 = C4295 + (22 * xc_math::pow(C3980, 21) / 71610739200. -
                                      20 * xc_math::pow(C3980, 19) / 5029516800.) *
                                         C3999;
        const double C4297 = (((C4124 - xc_math::pow(C3980, 24) / 1089728640000.) * C3956 *
                                   (C3956 - 1) * xc_math::pow(rhoA, C3956 - 2) * 0.0042 * C3965 +
                               C3956 * xc_math::pow(rhoA, C3956 - 1) * 0.0042 * C3965 * C4296) -
                              C3999 * C3956 * xc_math::pow(rhoA, C3956 - 1) * 0.0042 * C3965 * 24 *
                                  xc_math::pow(C3980, 23) / 1089728640000.) +
                             (C4124 - xc_math::pow(C3980, 24) / 1089728640000.) * 0.0042 * C3956 *
                                 xc_math::pow(rhoA, C3956 - 1) * C3986;
        const double C4298 = ((2 * C3980 / 9. - 4 * xc_math::pow(C3980, 3) / 60.) +
                              6 * xc_math::pow(C3980, 5) / 420.) *
                             C3999;
        const double C4299 =
            C4298 +
            (10 * xc_math::pow(C3980, 9) / 27720. - 8 * xc_math::pow(C3980, 7) / 3240.) * C3999;
        const double C4300 = C4299 + (14 * xc_math::pow(C3980, 13) / 2721600. -
                                      12 * xc_math::pow(C3980, 11) / 262080.) *
                                         C3999;
        const double C4301 = C4300 + (18 * xc_math::pow(C3980, 17) / 379209600. -
                                      16 * xc_math::pow(C3980, 15) / 30844800.) *
                                         C3999;
        const double C4302 = C4301 + (22 * xc_math::pow(C3980, 21) / 71610739200. -
                                      20 * xc_math::pow(C3980, 19) / 5029516800.) *
                                         C3999;
        const double C4303 = ((C4130 - xc_math::pow(C3980, 24) / 1089728640000.) * 0.0042 * C3956 *
                                  xc_math::pow(rhoA, C3956 - 1) +
                              0.0042 * xc_math::pow(rhoA, C3956) * C4302) -
                             C3999 * 0.0042 * xc_math::pow(rhoA, C3956) * 24 *
                                 xc_math::pow(C3980, 23) / 1089728640000.;
        const double C4304 = (((C4125 * 2 * C3973 / xc_math::pow(C3973, 4) -
                                (-C3986 * C4131 * 2 * C3973) / xc_math::pow(C3973, 4)) *
                                   C3993 -
                               C4297 / xc_math::pow(C3973, 2)) -
                              C4157 * C4131 / xc_math::pow(C3973, 2)) -
                             C4303 * C3986 / xc_math::pow(C3973, 2);
        const double C4305 =
            ((2 / 9. - 12 * xc_math::pow(C3980, 2) / 60.) + 30 * xc_math::pow(C3980, 4) / 420.) *
            C3999;
        const double C4306 =
            C4305 +
            (90 * xc_math::pow(C3980, 8) / 27720. - 56 * xc_math::pow(C3980, 6) / 3240.) * C3999;
        const double C4307 = C4306 + (182 * xc_math::pow(C3980, 12) / 2721600. -
                                      132 * xc_math::pow(C3980, 10) / 262080.) *
                                         C3999;
        const double C4308 = C4307 + (306 * xc_math::pow(C3980, 16) / 379209600. -
                                      240 * xc_math::pow(C3980, 14) / 30844800.) *
                                         C3999;
        const double C4309 = C4308 + (462 * xc_math::pow(C3980, 20) / 71610739200. -
                                      380 * xc_math::pow(C3980, 18) / 5029516800.) *
                                         C3999;
        const double C4310 = (((C4137 - 24 * xc_math::pow(C3980, 23) / 1089728640000.) * C3956 *
                                   xc_math::pow(rhoA, C3956 - 1) * 0.0042 * C3965 +
                               xc_math::pow(rhoA, C3956) * 0.0042 * C3965 * C4309) -
                              C3999 * xc_math::pow(rhoA, C3956) * 0.0042 * C3965 * 552 *
                                  xc_math::pow(C3980, 22) / 1089728640000.) +
                             (C4137 - 24 * xc_math::pow(C3980, 23) / 1089728640000.) * 0.0042 *
                                 xc_math::pow(rhoA, C3956) * C3986;
        const double C4311 = (((C4291 - C4304) + C4170 * C4138 / xc_math::pow(C3973, 2)) +
                              C4310 * C3999 / xc_math::pow(C3973, 2)) -
                             C3993 * C3999 * C4138 * 2 * C3973 / xc_math::pow(C3973, 4);
        const double C4312 = ((2 * C3980 / 9. - 4 * xc_math::pow(C3980, 3) / 60.) +
                              6 * xc_math::pow(C3980, 5) / 420.) *
                             C3999;
        const double C4313 =
            C4312 +
            (10 * xc_math::pow(C3980, 9) / 27720. - 8 * xc_math::pow(C3980, 7) / 3240.) * C3999;
        const double C4314 = C4313 + (14 * xc_math::pow(C3980, 13) / 2721600. -
                                      12 * xc_math::pow(C3980, 11) / 262080.) *
                                         C3999;
        const double C4315 = C4314 + (18 * xc_math::pow(C3980, 17) / 379209600. -
                                      16 * xc_math::pow(C3980, 15) / 30844800.) *
                                         C3999;
        const double C4316 = C4315 + (22 * xc_math::pow(C3980, 21) / 71610739200. -
                                      20 * xc_math::pow(C3980, 19) / 5029516800.) *
                                         C3999;
        const double C4317 = ((C4144 - xc_math::pow(C3980, 24) / 1089728640000.) * 0.0042 * C3956 *
                                  xc_math::pow(rhoA, C3956 - 1) +
                              0.0042 * xc_math::pow(rhoA, C3956) * C4316) -
                             C3999 * 0.0042 * xc_math::pow(rhoA, C3956) * 24 *
                                 xc_math::pow(C3980, 23) / 1089728640000.;
        const double C4318 =
            ((((((C4265 + C3986 * C4284) + C4112 * C4157) + C3993 * C4311) + C4139 * C4164) -
              C4191 * C4145 / C3973) -
             C4317 * C4019 / C3973) +
            C3993 * C4019 * C4145 / xc_math::pow(C3973, 2);
        const double C4319 =
            (C3956 * xc_math::pow(rhoA, C3956 - 1) * (C3964 / 2. + 0.0042 * C3965 / C3973) +
             C3986 * 0.0042 * xc_math::pow(rhoA, C3956) / C3973) -
            C3993 * xc_math::pow(rhoA, C3956) * 0.0042 * C3965 / xc_math::pow(C3973, 2);
        const double C4320 =
            ((2 / 9. - 12 * xc_math::pow(C3980, 2) / 60.) + 30 * xc_math::pow(C3980, 4) / 420.) *
            C3999;
        const double C4321 =
            C4320 +
            (90 * xc_math::pow(C3980, 8) / 27720. - 56 * xc_math::pow(C3980, 6) / 3240.) * C3999;
        const double C4322 = C4321 + (182 * xc_math::pow(C3980, 12) / 2721600. -
                                      132 * xc_math::pow(C3980, 10) / 262080.) *
                                         C3999;
        const double C4323 = C4322 + (306 * xc_math::pow(C3980, 16) / 379209600. -
                                      240 * xc_math::pow(C3980, 14) / 30844800.) *
                                         C3999;
        const double C4324 = C4323 + (462 * xc_math::pow(C3980, 20) / 71610739200. -
                                      380 * xc_math::pow(C3980, 18) / 5029516800.) *
                                         C3999;
        const double C4325 =
            ((C4152 - 24 * xc_math::pow(C3980, 23) / 1089728640000.) * C4319 + C4147 * C4324) -
            C3999 * C4147 * 552 * xc_math::pow(C3980, 22) / 1089728640000.;
        tensor.upper[0] = (C4318 - C4032 * C4325) - C4153 * C4204;

        const double C4326 = 4. * Pi;
        const double C4327 = 9. * Pi;
        const double C4328 = rhoA + 1e-16;
        const double C4329 = -2. / 3.;
        const double C4330 = 1. / 3.;
        const double C4331 = 4. / 3.;
        const double C4332 = 5. / 3.;
        const double C4333 = 8. / 3.;
        const double C4334 = 9. / 3.;
        const double C4335 = 12. / 3.;
        const double C4336 = 24. / 3.;
        const double C4337 = xc_math::sqrt(sigmaAa);
        const double C4338 = 2 * C4337;
        const double C4339 = 3. / C4326;
        const double C4340 = xc_math::pow(C4328, C4329);
        const double C4341 = xc_math::pow(C4328, C4330);
        const double C4342 = xc_math::pow(C4328, C4331);
        const double C4343 = xc_math::pow(C4328, C4332);
        const double C4344 = xc_math::pow(C4328, C4333);
        const double C4345 = xc_math::pow(C4328, C4334);
        const double C4346 = xc_math::pow(C4328, C4335);
        const double C4347 = xc_math::pow(C4328, C4336);
        const double C4348 = xc_math::pow(rhoA, C4330);
        const double C4349 = xc_math::pow(rhoA, C4331);
        const double C4350 = 2. * C4344;
        const double C4351 = 3. * C4344;
        const double C4352 = 4. * C4340;
        const double C4353 = 4. * C4341;
        const double C4354 = 4. * C4348;
        const double C4355 = 16. * C4343;
        const double C4356 = 24. * C4343;
        const double C4357 = C4341 * sigmaAa;
        const double C4358 = sigmaAa * C4340;
        const double C4359 = C4337 / C4342;
        const double C4360 = xc_math::pow(C4339, C4330);
        const double C4361 = -8. * C4357;
        const double C4362 = -8. * C4358;
        const double C4363 = -0.0672 * C4357;
        const double C4364 = 3. * C4360;
        const double C4365 = C4337 * C4352;
        const double C4366 = C4337 * C4353;
        const double C4367 = C4342 * C4351;
        const double C4368 = C4342 * C4356;
        const double C4369 = C4344 * C4353;
        const double C4370 = excgrid::internal::AsinhOverX(C4359);
        const double C4371 = excgrid::internal::AsinhOverXDerivX2(C4359);
        const double C4372 = excgrid::internal::AsinhOverXDeriv2X2(C4359);
        const double C4373 = xc_math::pow(C4359, 2);
        const double C4374 = 0.0084 * C4373;
        const double C4375 = 3. * C4369;
        const double C4376 = C4346 * C4367;
        const double C4377 = C4370 * C4361;
        const double C4378 = C4370 * C4362;
        const double C4379 = C4371 * C4338;
        const double C4380 = C4372 * C4338;
        const double C4381 = C4373 * C4370;
        const double C4382 = C4373 + 1.;
        const double C4383 = xc_math::pow(C4367, 2);
        const double C4384 = 0.0252 * C4381;
        const double C4385 = 3. * C4376;
        const double C4386 = C4379 * C4365;
        const double C4387 = C4379 * C4366;
        const double C4388 = C4380 * C4366;
        const double C4389 = C4368 + C4375;
        const double C4390 = C4377 / C4367;
        const double C4391 = C4378 / 3.;
        const double C4392 = xc_math::sqrt(C4382);
        const double C4393 = 2 * C4392;
        const double C4394 = C4345 * C4387;
        const double C4395 = C4357 * C4387;
        const double C4396 = C4377 * C4389;
        const double C4397 = C4384 + 1.;
        const double C4398 = 1. / C4392;
        const double C4399 = C4386 / 3.;
        const double C4400 = C4387 / 3.;
        const double C4401 = C4388 / 3.;
        const double C4402 = 2. * C4397;
        const double C4403 = 8. * C4395;
        const double C4404 = 12. * C4394;
        const double C4405 = C4367 * C4393;
        const double C4406 = C4397 * C4363;
        const double C4407 = C4370 + C4398;
        const double C4408 = -C4400;
        const double C4409 = -C4401;
        const double C4410 = C4374 / C4397;
        const double C4411 = C4396 / 3.;
        const double C4412 = xc_math::pow(C4397, 2);
        const double C4413 = C4373 * C4407;
        const double C4414 = C4405 * C4382;
        const double C4415 = C4407 * C4361;
        const double C4416 = C4412 * C4350;
        const double C4417 = C4412 * C4355;
        const double C4418 = C4364 + C4410;
        const double C4419 = C4403 / C4385;
        const double C4420 = C4404 / 9.;
        const double C4421 = C4406 / C4367;
        const double C4422 = C4408 / C4346;
        const double C4423 = C4409 / C4346;
        const double C4424 = 0.0252 * C4413;
        const double C4425 = C4373 * C4422;
        const double C4426 = C4422 * C4361;
        const double C4427 = C4423 * C4338;
        const double C4428 = C4327 / C4418;
        const double C4429 = C4361 / C4414;
        const double C4430 = C4415 / C4367;
        const double C4431 = C4417 / 3.;
        const double C4432 = xc_math::pow(C4418, 2);
        const double C4433 = C4427 * C4366;
        const double C4434 = C4391 + C4426;
        const double C4435 = C4425 + C4390;
        const double C4436 = C4402 - C4424;
        const double C4437 = C4422 - C4429;
        const double C4438 = xc_math::sqrt(C4428);
        const double C4439 = 0.0252 * C4435;
        const double C4440 = 0.0504 * C4435;
        const double C4441 = 2 * C4438;
        const double C4442 = C4349 * C4436;
        const double C4443 = C4367 * C4434;
        const double C4444 = C4373 * C4437;
        const double C4445 = C4435 * C4397;
        const double C4446 = C4436 * C4354;
        const double C4447 = C4437 * C4361;
        const double C4448 = C4438 * C4340;
        const double C4449 = C4438 * C4341;
        const double C4450 = C4399 + C4433;
        const double C4451 = 0.0042 * C4442;
        const double C4452 = 2. * C4449;
        const double C4453 = C4346 * C4450;
        const double C4454 = C4373 * C4439;
        const double C4455 = C4432 * C4441;
        const double C4456 = C4445 * C4350;
        const double C4457 = C4445 * C4355;
        const double C4458 = C4444 + C4430;
        const double C4459 = C4443 - C4411;
        const double C4460 = C4446 / 3.;
        const double C4461 = C4448 / 3.;
        const double C4462 = 0.0084 * C4454;
        const double C4463 = 0.0252 * C4458;
        const double C4464 = 0.0504 * C4456;
        const double C4465 = C4412 * C4455;
        const double C4466 = 0.33 / C4452;
        const double C4467 = C4453 / 3.;
        const double C4468 = C4459 / C4383;
        const double C4469 = xc_math::pow(C4452, 2);
        const double C4470 = C4431 + C4464;
        const double C4471 = C4420 - C4467;
        const double C4472 = C4421 - C4462;
        const double C4473 = C4440 - C4463;
        const double C4474 = excgrid::internal::SrB88B0(C4466);
        const double C4475 = excgrid::internal::SrB88B1(C4466);
        const double C4476 = C4349 * C4473;
        const double C4477 = C4373 * C4471;
        const double C4478 = C4473 * C4354;
        const double C4479 = C4474 * C4451;
        const double C4480 = Pi * C4472;
        const double C4481 = 9. * C4480;
        const double C4482 = C4476 + C4460;
        const double C4483 = C4477 / C4347;
        const double C4484 = 0.0042 * C4482;
        const double C4485 = C4341 * C4481;
        const double C4486 = C4483 + C4419;
        const double C4487 = C4474 * C4484;
        const double C4488 = C4486 + C4468;
        const double C4489 = C4485 / C4465;
        const double C4490 = C4461 - C4489;
        const double C4491 = 0.66 * C4490;
        const double C4492 = C4475 * C4491;
        const double C4493 = -C4492;
        const double C4494 = C4493 / C4469;
        const double C4495 = C4494 * C4451;
        const double C4496 = C4487 + C4495;
        tensor.upper[4] =
            -(xc_math::pow(C4416, 2) *
                  ((C4416 *
                        ((C4474 * 0.0042 *
                              ((C4349 * (0.0504 * C4488 -
                                         0.0252 * ((C4373 * (C4471 / C4347 -
                                                             (C4414 * C4362 / 3. -
                                                              -8. * C4357 *
                                                                  (C4405 * C4361 / C4367 +
                                                                   (C4367 * -16. * C4357 / C4405 +
                                                                    2 * C4392 * C4389 / 3.) *
                                                                       C4382)) /
                                                                 xc_math::pow(C4414, 2)) +
                                                    C4447 / C4367) +
                                                   (C4367 * (C4407 * C4362 / 3. + C4447) -
                                                    C4415 * C4389 / 3.) /
                                                       C4383)) +
                                C4478 / 3.) +
                               (C4436 * 4. * xc_math::pow(rhoA, C4329) / 3. + C4478) / 3.) +
                          C4494 * C4484) +
                         (-0.0042 * C4482 * C4492 / C4469 +
                          0.0042 * C4442 *
                              (C4492 * 4. * C4490 * C4452 -
                               C4469 *
                                   (C4475 * 0.66 *
                                        ((C4438 * -2. * xc_math::pow(C4328, -5. / 3.) / 3. -
                                          C4340 * C4481 / C4465) /
                                             3. -
                                         (C4465 * (C4341 * 9. * Pi *
                                                       ((C4367 * (C4397 * -0.0672 * C4358 / 3. +
                                                                  0.0252 * C4435 * C4363) -
                                                         C4406 * C4389 / 3.) /
                                                            C4383 -
                                                        0.0084 * (C4373 * 0.0252 * C4488 +
                                                                  0.0252 * C4435 * C4361 / C4367)) +
                                                   9. * C4480 * C4340 / 3.) -
                                          C4485 * (C4412 * (C4432 * -18. * C4480 / C4465 +
                                                            2 * C4438 * C4418 * 2 * C4472 / C4412) +
                                                   0.0504 * C4445 * C4455)) /
                                             xc_math::pow(C4465, 2)) +
                                    (-excgrid::internal::SrB88B2(C4466) * C4491) / C4469 * C4491)) /
                              xc_math::pow(C4452, 4))) +
                    C4470 * C4496) -
                   (C4479 *
                        ((C4412 * 80. * xc_math::pow(C4328, 2. / 3.) / 3. + 0.0504 * C4457) / 3. +
                         0.0504 * (C4457 / 3. + (C4435 * C4439 + C4488 * C4397) * C4350)) +
                    C4496 * C4470)) -
              (C4416 * C4496 - C4479 * C4470) * 2 * C4470 * C4416) /
            xc_math::pow(C4416, 4);

        const double C4497 = 4. * Pi;
        const double C4498 = 9. * Pi;
        const double C4499 = rhoA + 1e-16;
        const double C4500 = sigmaAa + SigmaGuard;
        const double C4501 = -2. / 3.;
        const double C4502 = 1. / 3.;
        const double C4503 = 4. / 3.;
        const double C4504 = 5. / 3.;
        const double C4505 = 8. / 3.;
        const double C4506 = 12. / 3.;
        const double C4507 = 3. / C4497;
        const double C4508 = xc_math::sqrt(C4500);
        const double C4509 = xc_math::pow(C4499, C4501);
        const double C4510 = xc_math::pow(C4499, C4502);
        const double C4511 = xc_math::pow(C4499, C4503);
        const double C4512 = xc_math::pow(C4499, C4504);
        const double C4513 = xc_math::pow(C4499, C4505);
        const double C4514 = xc_math::pow(C4499, C4506);
        const double C4515 = xc_math::pow(rhoA, C4502);
        const double C4516 = xc_math::pow(rhoA, C4503);
        const double C4517 = -8. * C4510;
        const double C4518 = 0.0084 * C4508;
        const double C4519 = 2 * C4508;
        const double C4520 = 2. * C4513;
        const double C4521 = 3. * C4513;
        const double C4522 = 3. * C4514;
        const double C4523 = 4. * C4510;
        const double C4524 = 4. * C4515;
        const double C4525 = 16. * C4512;
        const double C4526 = C4508 * C4513;
        const double C4527 = C4510 * sigmaAa;
        const double C4528 = C4508 / C4511;
        const double C4529 = xc_math::pow(C4507, C4502);
        const double C4530 = -8. * C4527;
        const double C4531 = -0.0672 * C4527;
        const double C4532 = 2 * C4526;
        const double C4533 = 3. * C4529;
        const double C4534 = C4508 * C4523;
        const double C4535 = C4511 * C4521;
        const double C4536 = C4514 * C4526;
        const double C4537 = excgrid::internal::AsinhOverX(C4528);
        const double C4538 = excgrid::internal::AsinhOverXDerivX2(C4528);
        const double C4539 = excgrid::internal::AsinhOverXDeriv2X2(C4528);
        const double C4540 = xc_math::pow(C4528, 2);
        const double C4541 = 0.0084 * C4540;
        const double C4542 = C4537 * C4508;
        const double C4543 = C4537 * C4517;
        const double C4544 = C4537 * C4530;
        const double C4545 = C4538 * C4519;
        const double C4546 = C4539 * C4519;
        const double C4547 = C4540 * C4537;
        const double C4548 = C4540 + 1.;
        const double C4549 = C4538 / C4508;
        const double C4550 = 0.0252 * C4547;
        const double C4551 = C4545 * C4523;
        const double C4552 = C4545 * C4534;
        const double C4553 = C4542 / C4526;
        const double C4554 = C4544 / C4535;
        const double C4555 = C4545 / C4532;
        const double C4556 = C4546 / C4532;
        const double C4557 = xc_math::sqrt(C4548);
        const double C4558 = 2 * C4557;
        const double C4559 = C4508 * C4552;
        const double C4560 = C4540 * C4555;
        const double C4561 = C4555 * C4530;
        const double C4562 = C4556 * C4519;
        const double C4563 = C4550 + 1.;
        const double C4564 = 1. / C4557;
        const double C4565 = C4551 / C4519;
        const double C4566 = C4552 / 3.;
        const double C4567 = 2. * C4563;
        const double C4568 = C4526 * C4558;
        const double C4569 = C4535 * C4558;
        const double C4570 = C4563 * C4518;
        const double C4571 = C4563 * C4531;
        const double C4572 = C4537 + C4564;
        const double C4573 = C4543 + C4561;
        const double C4574 = C4549 + C4562;
        const double C4575 = C4560 + C4553;
        const double C4576 = -C4566;
        const double C4577 = C4541 / C4563;
        const double C4578 = C4559 / 3.;
        const double C4579 = xc_math::pow(C4563, 2);
        const double C4580 = 0.0252 * C4575;
        const double C4581 = 0.0504 * C4575;
        const double C4582 = C4540 * C4572;
        const double C4583 = C4568 * C4548;
        const double C4584 = C4569 * C4548;
        const double C4585 = C4572 * C4508;
        const double C4586 = C4572 * C4530;
        const double C4587 = C4574 * C4534;
        const double C4588 = C4575 * C4563;
        const double C4589 = C4579 * C4520;
        const double C4590 = C4579 * C4525;
        const double C4591 = C4533 + C4577;
        const double C4592 = -C4578;
        const double C4593 = C4570 / C4526;
        const double C4594 = C4571 / C4535;
        const double C4595 = C4573 / C4535;
        const double C4596 = C4576 / C4514;
        const double C4597 = 0.0252 * C4582;
        const double C4598 = C4540 * C4580;
        const double C4599 = C4540 * C4596;
        const double C4600 = C4588 * C4520;
        const double C4601 = C4565 + C4587;
        const double C4602 = C4498 / C4591;
        const double C4603 = C4508 / C4583;
        const double C4604 = C4530 / C4584;
        const double C4605 = C4585 / C4526;
        const double C4606 = C4586 / C4535;
        const double C4607 = C4590 / 3.;
        const double C4608 = C4592 / C4536;
        const double C4609 = xc_math::pow(C4591, 2);
        const double C4610 = 0.0084 * C4598;
        const double C4611 = C4540 * C4601;
        const double C4612 = C4599 + C4554;
        const double C4613 = C4555 - C4603;
        const double C4614 = C4567 - C4597;
        const double C4615 = C4596 - C4604;
        const double C4616 = xc_math::sqrt(C4602);
        const double C4617 = 0.0252 * C4612;
        const double C4618 = 0.0504 * C4612;
        const double C4619 = 2 * C4616;
        const double C4620 = C4516 * C4614;
        const double C4621 = C4540 * C4613;
        const double C4622 = C4540 * C4615;
        const double C4623 = C4612 * C4563;
        const double C4624 = C4614 * C4524;
        const double C4625 = C4616 * C4509;
        const double C4626 = C4616 * C4510;
        const double C4627 = C4593 - C4610;
        const double C4628 = C4611 / C4522;
        const double C4629 = 0.0042 * C4620;
        const double C4630 = 2. * C4626;
        const double C4631 = C4540 * C4617;
        const double C4632 = C4609 * C4619;
        const double C4633 = C4623 * C4520;
        const double C4634 = Pi * C4627;
        const double C4635 = C4621 + C4605;
        const double C4636 = C4622 + C4606;
        const double C4637 = C4608 - C4628;
        const double C4638 = C4624 / 3.;
        const double C4639 = C4625 / 3.;
        const double C4640 = 0.0084 * C4631;
        const double C4641 = 0.0252 * C4635;
        const double C4642 = 0.0252 * C4636;
        const double C4643 = 0.0504 * C4633;
        const double C4644 = 9. * C4634;
        const double C4645 = C4579 * C4632;
        const double C4646 = C4637 + C4595;
        const double C4647 = 0.33 / C4630;
        const double C4648 = xc_math::pow(C4630, 2);
        const double C4649 = C4510 * C4644;
        const double C4650 = C4607 + C4643;
        const double C4651 = C4581 - C4641;
        const double C4652 = C4594 - C4640;
        const double C4653 = C4618 - C4642;
        const double C4654 = excgrid::internal::SrB88B0(C4647);
        const double C4655 = excgrid::internal::SrB88B1(C4647);
        const double C4656 = -0.66 * C4649;
        const double C4657 = C4516 * C4651;
        const double C4658 = C4516 * C4653;
        const double C4659 = C4654 * C4629;
        const double C4660 = Pi * C4652;
        const double C4661 = 9. * C4660;
        const double C4662 = C4655 * C4656;
        const double C4663 = C4658 + C4638;
        const double C4664 = 0.0042 * C4663;
        const double C4665 = C4510 * C4661;
        const double C4666 = C4662 / C4645;
        const double C4667 = C4654 * C4664;
        const double C4668 = -C4666;
        const double C4669 = C4665 / C4645;
        const double C4670 = C4639 - C4669;
        const double C4671 = C4668 / C4648;
        const double C4672 = 0.66 * C4670;
        const double C4673 = C4655 * C4672;
        const double C4674 = -C4673;
        const double C4675 = C4674 / C4648;
        const double C4676 = C4675 * C4629;
        const double C4677 = C4667 + C4676;
        tensor.upper[7] =
            -(xc_math::pow(C4589, 2) *
                  ((C4589 *
                        ((C4654 * 0.0042 *
                              (C4516 * (0.0504 * C4646 -
                                        0.0252 * ((C4540 * ((-C4601 / 3.) / C4514 -
                                                            (C4584 * C4517 -
                                                             -8. * C4527 *
                                                                 (C4569 * C4508 / C4526 +
                                                                  C4548 * C4535 * C4519 / C4568)) /
                                                                xc_math::pow(C4584, 2)) +
                                                   C4615 * C4508 / C4526) +
                                                  (C4572 * C4517 + C4613 * C4530) / C4535)) +
                               C4651 * C4524 / 3.) +
                          C4671 * C4664) +
                         (-0.0042 * C4657 * C4673 / C4648 +
                          0.0042 * C4620 *
                              (C4673 * 2. * C4626 * -4. * C4649 / C4645 -
                               C4648 *
                                   (C4655 * 0.66 *
                                        ((-C4509 * C4644 / C4579) / (3. * C4632) -
                                         (C4645 * C4510 * 9. * Pi *
                                              ((C4563 * -0.0672 * C4510 + 0.0252 * C4575 * C4531) /
                                                   C4535 -
                                               0.0084 * (C4540 * 0.0252 * C4646 +
                                                         0.0252 * C4612 * C4508 / C4526)) -
                                          C4665 * (C4579 * (C4609 * -18. * C4634 / C4645 +
                                                            2 * C4616 * C4591 * 2 * C4627 / C4579) +
                                                   0.0504 * C4588 * C4632)) /
                                             xc_math::pow(C4645, 2)) +
                                    (-excgrid::internal::SrB88B2(C4647) * C4656 / C4645) / C4648 *
                                        C4672)) /
                              xc_math::pow(C4630, 4))) +
                    0.0504 * C4600 * C4677) -
                   (C4659 * (0.0504 * C4588 * C4525 / 3. +
                             0.0504 * (C4612 * C4580 + C4646 * C4563) * C4520) +
                    (C4654 * 0.0042 * C4657 + C4671 * C4629) * C4650)) -
              (C4589 * C4677 - C4659 * C4650) * 0.1008 * C4600 * C4589) /
            xc_math::pow(C4589, 4);

        const double C4678 = 4. * Pi;
        const double C4679 = 9. * Pi;
        const double C4680 = rhoA + 1e-16;
        const double C4681 = 1. / 3.;
        const double C4682 = 4. / 3.;
        const double C4683 = 8. / 3.;
        const double C4684 = 16. / 3.;
        const double C4685 = xc_math::sqrt(sigmaAa);
        const double C4686 = 3. / C4678;
        const double C4687 = xc_math::pow(C4680, C4681);
        const double C4688 = xc_math::pow(C4680, C4682);
        const double C4689 = xc_math::pow(C4680, C4683);
        const double C4690 = xc_math::pow(C4680, C4684);
        const double C4691 = xc_math::pow(rhoA, C4682);
        const double C4692 = 2. * C4689;
        const double C4693 = C4685 / C4688;
        const double C4694 = xc_math::pow(C4686, C4681);
        const double C4695 = 3. * C4694;
        const double C4696 = excgrid::internal::AsinhOverX(C4693);
        const double C4697 = excgrid::internal::AsinhOverXDerivX2(C4693);
        const double C4698 = excgrid::internal::AsinhOverXDeriv2X2(C4693);
        const double C4699 = xc_math::pow(C4693, 2);
        const double C4700 = 0.0084 * C4699;
        const double C4701 = C4699 * C4696;
        const double C4702 = C4699 + 1.;
        const double C4703 = C4696 / C4689;
        const double C4704 = C4697 / C4689;
        const double C4705 = C4697 / C4690;
        const double C4706 = C4698 / C4689;
        const double C4707 = 0.0252 * C4701;
        const double C4708 = C4699 * C4704;
        const double C4709 = C4699 * C4706;
        const double C4710 = C4704 / C4689;
        const double C4711 = xc_math::sqrt(C4702);
        const double C4712 = C4702 * C4711;
        const double C4713 = C4707 + 1.;
        const double C4714 = C4708 + C4703;
        const double C4715 = 1. / C4711;
        const double C4716 = C4709 / C4689;
        const double C4717 = 0.0084 * C4713;
        const double C4718 = 0.0252 * C4714;
        const double C4719 = 0.0504 * C4714;
        const double C4720 = 2. * C4713;
        const double C4721 = C4712 * 2;
        const double C4722 = C4714 * C4713;
        const double C4723 = C4696 + C4715;
        const double C4724 = C4716 + C4705;
        const double C4725 = C4700 / C4713;
        const double C4726 = xc_math::pow(C4713, 2);
        const double C4727 = C4699 * C4718;
        const double C4728 = C4699 * C4723;
        const double C4729 = C4721 * C4689;
        const double C4730 = C4722 * C4692;
        const double C4731 = C4726 * C4692;
        const double C4732 = C4695 + C4725;
        const double C4733 = C4724 + C4710;
        const double C4734 = C4717 / C4689;
        const double C4735 = C4723 / C4689;
        const double C4736 = 0.0084 * C4727;
        const double C4737 = 0.0252 * C4728;
        const double C4738 = 0.0504 * C4730;
        const double C4739 = 1 / C4729;
        const double C4740 = C4679 / C4732;
        const double C4741 = xc_math::pow(C4732, 2);
        const double C4742 = C4704 - C4739;
        const double C4743 = C4720 - C4737;
        const double C4744 = C4734 - C4736;
        const double C4745 = xc_math::sqrt(C4740);
        const double C4746 = 2 * C4745;
        const double C4747 = C4691 * C4743;
        const double C4748 = C4699 * C4742;
        const double C4749 = C4745 * C4687;
        const double C4750 = Pi * C4744;
        const double C4751 = C4742 / C4689;
        const double C4752 = 0.0042 * C4747;
        const double C4753 = 2. * C4749;
        const double C4754 = 9. * C4750;
        const double C4755 = C4741 * C4746;
        const double C4756 = C4748 + C4735;
        const double C4757 = 0.0252 * C4756;
        const double C4758 = C4687 * C4754;
        const double C4759 = C4726 * C4755;
        const double C4760 = 0.33 / C4753;
        const double C4761 = xc_math::pow(C4753, 2);
        const double C4762 = -0.66 * C4758;
        const double C4763 = C4719 - C4757;
        const double C4764 = excgrid::internal::SrB88B0(C4760);
        const double C4765 = excgrid::internal::SrB88B1(C4760);
        const double C4766 = xc_math::pow(C4759, 2);
        const double C4767 = C4691 * C4763;
        const double C4768 = C4764 * C4752;
        const double C4769 = C4765 * C4762;
        const double C4770 = 0.0042 * C4767;
        const double C4771 = C4769 / C4759;
        const double C4772 = C4764 * C4770;
        const double C4773 = -C4771;
        const double C4774 = C4773 / C4761;
        const double C4775 = C4774 * C4752;
        const double C4776 = C4772 + C4775;
        tensor.upper[9] =
            -(xc_math::pow(C4731, 2) *
                  ((C4731 *
                        ((C4764 * 0.0042 * C4691 *
                              (0.0504 * C4733 -
                               0.0252 *
                                   ((C4699 * (C4706 / C4689 -
                                              (-2 * (C4702 / (C4711 * 2 * C4689) + C4711 / C4689) *
                                               C4689) /
                                                  xc_math::pow(C4729, 2)) +
                                     C4751) +
                                    C4751)) +
                          C4774 * C4770) +
                         (-0.0042 * C4767 * C4769 / (C4759 * C4761) +
                          0.0042 * C4747 *
                              (2. * C4749 * -4. * C4758 * C4769 / C4766 -
                               C4761 *
                                   (C4759 * (C4765 * -0.66 * C4687 * 9. * Pi *
                                                 (0.00021168 * C4714 / C4689 -
                                                  0.0084 * (C4699 * 0.0252 * C4733 +
                                                            C4714 * 0.0252 / C4689)) +
                                             (-excgrid::internal::SrB88B2(C4760) * C4762 / C4759) /
                                                 C4761 * C4762) -
                                    C4769 * (C4726 * (C4744 * Pi * -18. / (C4745 * 2 * C4726) +
                                                      2 * C4745 * C4732 * 2 * C4744 / C4726) +
                                             0.0504 * C4722 * C4755)) /
                                   C4766) /
                              xc_math::pow(C4753, 4))) +
                    0.0504 * C4730 * C4776) -
                   (C4768 * 0.0504 * (C4714 * C4718 + C4733 * C4713) * C4692 + C4776 * C4738)) -
              (C4731 * C4776 - C4768 * C4738) * 0.1008 * C4730 * C4731) /
            xc_math::pow(C4731, 4);
    }
    if (0.33 /
            (2. *
             xc_math::sqrt(
                 9. * Pi /
                 (3. * xc_math::pow(3. / (4. * Pi), 1. / 3.) +
                  0.0084 *
                      xc_math::pow(xc_math::sqrt(sigmaBb) / xc_math::pow(rhoB + 1e-16, 4. / 3.),
                                   2) /
                      (xc_math::log(
                           xc_math::sqrt(sigmaBb) / xc_math::pow(rhoB + 1e-16, 4. / 3.) +
                           xc_math::sqrt(xc_math::pow(xc_math::sqrt(sigmaBb) /
                                                          xc_math::pow(rhoB + 1e-16, 4. / 3.),
                                                      2) +
                                         1.)) *
                           0.0252 * xc_math::sqrt(sigmaBb) / xc_math::pow(rhoB + 1e-16, 4. / 3.) +
                       1.))) *
             xc_math::pow(rhoB + 1e-16, 1. / 3.)) <
        1.)
    {
        const double C2917 = 4. * Pi;
        const double C2918 = 9. * Pi;
        const double C2919 = rhoB + 1e-16;
        const double C2920 = 1. / 3.;
        const double C2921 = 4. / 3.;
        const double C2922 = xc_math::sqrt(sigmaBb);
        const double C2923 = 0.0252 * C2922;
        const double C2924 = 3. / C2917;
        const double C2925 = xc_math::pow(C2919, C2920);
        const double C2926 = xc_math::pow(C2919, C2921);
        const double C2927 = C2922 / C2926;
        const double C2928 = xc_math::pow(C2924, C2920);
        const double C2929 = 3. * C2928;
        const double C2930 = xc_math::pow(C2927, 2);
        const double C2931 = 0.0084 * C2930;
        const double C2932 = C2930 + 1.;
        const double C2933 = xc_math::sqrt(C2932);
        const double C2934 = C2927 + C2933;
        const double C2935 = xc_math::log(C2934);
        const double C2936 = C2935 * C2923;
        const double C2937 = C2936 / C2926;
        const double C2938 = C2937 + 1.;
        const double C2939 = C2931 / C2938;
        const double C2940 = C2929 + C2939;
        const double C2941 = C2918 / C2940;
        const double C2942 = xc_math::sqrt(C2941);
        const double C2943 = C2942 * C2925;
        const double C2944 = 2. * C2943;
        const double C2945 = 0.33 / C2944;
        const double C2946 = xc_math::pow(C2945, 3);
        const double C2947 = 4. * C2946;
        const double C2949 = 1;
        const double C2950 = C2920 * xc_math::pow(C2919, C2920 - 1) * C2949;
        const double C2951 = C2921 * xc_math::pow(C2919, C2921 - 1) * C2949;
        const double C2952 =
            (-C2951 * xc_math::sqrt(sigmaBb + SigmaGuard)) / xc_math::pow(C2926, 2);
        const double C2953 = 2 * C2927 * C2952;
        const double C2954 = 0.0084 * C2953;
        const double C2955 = C2953;
        const double C2956 = C2952 + C2955 / (2 * xc_math::sqrt(C2932));
        const double C2957 = C2956 / C2934;
        const double C2958 = C2923 * C2957;
        const double C2959 = C2958 / C2926 - C2951 * C2936 / xc_math::pow(C2926, 2);
        const double C2960 = C2959;
        const double C2961 = C2954 / C2938 - C2960 * C2931 / xc_math::pow(C2938, 2);
        const double C2962 = C2961;
        const double C2963 = (-C2962 * C2918) / xc_math::pow(C2940, 2);
        const double C2964 =
            C2963 * C2925 / (2 * xc_math::sqrt(C2941)) + xc_math::sqrt(C2941) * C2950;
        const double C2965 = 2. * C2964;
        const double C2966 = -0.33 * C2965 / xc_math::pow(C2944, 2);
        const double C2967 = 3 * xc_math::pow(C2945, 2) * C2966;
        const double C2968 = 4. * C2967;
        const double C3225 =
            C2920 * (C2920 - 1) * xc_math::pow(C2919, C2920 - 2) * xc_math::pow(C2949, 2);
        const double C3226 =
            C2921 * (C2921 - 1) * xc_math::pow(C2919, C2921 - 2) * xc_math::pow(C2949, 2);
        const double C3227 = C2951 * C2951 * xc_math::sqrt(sigmaBb + SigmaGuard) * 2 * C2926 /
                                 xc_math::pow(C2926, 4) -
                             C3226 * xc_math::sqrt(sigmaBb + SigmaGuard) / xc_math::pow(C2926, 2);
        const double C3228 = 2 * xc_math::pow(C2952, 2) + 2 * C2927 * C3227;
        const double C3229 = 0.0084 * C3228;
        const double C3230 = C3228;
        const double C3231 = (C3227 + C3230 / (2 * xc_math::sqrt(C2932))) -
                             xc_math::pow(C2955, 2) /
                                 (xc_math::sqrt(C2932) * xc_math::pow(2 * xc_math::sqrt(C2932), 2));
        const double C3232 = C3231 / C2934 - xc_math::pow(C2956, 2) / xc_math::pow(C2934, 2);
        const double C3233 = C2923 * C3232;
        const double C3234 =
            ((C3233 / C2926 + ((-C2958) / xc_math::pow(C2926, 2) -
                               (-C2951 * C2936 * 2 * C2926) / xc_math::pow(C2926, 4)) *
                                  C2951) -
             C3226 * C2936 / xc_math::pow(C2926, 2)) -
            C2958 * C2951 / xc_math::pow(C2926, 2);
        const double C3235 = C3234;
        const double C3236 =
            ((C3229 / C2938 + ((-C2954) / xc_math::pow(C2938, 2) -
                               (-C2960 * C2931 * 2 * C2938) / xc_math::pow(C2938, 4)) *
                                  C2960) -
             C3235 * C2931 / xc_math::pow(C2938, 2)) -
            C2954 * C2960 / xc_math::pow(C2938, 2);
        const double C3237 = C3236;
        const double C3238 = C2962 * C2962 * C2918 * 2 * C2940 / xc_math::pow(C2940, 4) -
                             C3237 * C2918 / xc_math::pow(C2940, 2);
        const double C3239 =
            ((C3238 * C2925 + C2950 * C2963) / (2 * xc_math::sqrt(C2941)) +
             (C2950 / (2 * xc_math::sqrt(C2941)) -
              C2963 * C2925 / (xc_math::sqrt(C2941) * xc_math::pow(2 * xc_math::sqrt(C2941), 2))) *
                 C2963) +
            xc_math::sqrt(C2941) * C3225;
        const double C3240 = 2. * C3239;
        const double C3241 = -0.33 * C3240 / xc_math::pow(C2944, 2) -
                             C2965 * -0.33 * C2965 * 2 * C2944 / xc_math::pow(C2944, 4);
        const double C3242 =
            6 * C2945 * xc_math::pow(C2966, 2) + 3 * xc_math::pow(C2945, 2) * C3241;
        const double C3243 = 4. * C3242;
        const double C2987 =
            C2920 * (C2920 - 1) * xc_math::pow(C2919, C2920 - 2) * xc_math::pow(C2949, 2);
        const double C2988 =
            C2921 * (C2921 - 1) * xc_math::pow(C2919, C2921 - 2) * xc_math::pow(C2949, 2);
        const double C2989 = C2951 * C2951 * xc_math::sqrt(sigmaBb + SigmaGuard) * 2 * C2926 /
                                 xc_math::pow(C2926, 4) -
                             C2988 * xc_math::sqrt(sigmaBb + SigmaGuard) / xc_math::pow(C2926, 2);
        const double C2990 = 2 * xc_math::pow(C2952, 2) + 2 * C2927 * C2989;
        const double C2991 = 0.0084 * C2990;
        const double C2992 = C2990;
        const double C2993 = (C2989 + C2992 / (2 * xc_math::sqrt(C2932))) -
                             xc_math::pow(C2955, 2) /
                                 (xc_math::sqrt(C2932) * xc_math::pow(2 * xc_math::sqrt(C2932), 2));
        const double C2994 = C2993 / C2934 - xc_math::pow(C2956, 2) / xc_math::pow(C2934, 2);
        const double C2995 = C2923 * C2994;
        const double C2996 =
            ((C2995 / C2926 + ((-C2958) / xc_math::pow(C2926, 2) -
                               (-C2951 * C2936 * 2 * C2926) / xc_math::pow(C2926, 4)) *
                                  C2951) -
             C2988 * C2936 / xc_math::pow(C2926, 2)) -
            C2958 * C2951 / xc_math::pow(C2926, 2);
        const double C2997 = C2996;
        const double C2998 =
            ((C2991 / C2938 + ((-C2954) / xc_math::pow(C2938, 2) -
                               (-C2960 * C2931 * 2 * C2938) / xc_math::pow(C2938, 4)) *
                                  C2960) -
             C2997 * C2931 / xc_math::pow(C2938, 2)) -
            C2954 * C2960 / xc_math::pow(C2938, 2);
        const double C2999 = C2998;
        const double C3000 = C2962 * C2962 * C2918 * 2 * C2940 / xc_math::pow(C2940, 4) -
                             C2999 * C2918 / xc_math::pow(C2940, 2);
        const double C3001 =
            ((C3000 * C2925 + C2950 * C2963) / (2 * xc_math::sqrt(C2941)) +
             (C2950 / (2 * xc_math::sqrt(C2941)) -
              C2963 * C2925 / (xc_math::sqrt(C2941) * xc_math::pow(2 * xc_math::sqrt(C2941), 2))) *
                 C2963) +
            xc_math::sqrt(C2941) * C2987;
        const double C3002 = 2. * C3001;
        const double C3003 = -0.33 * C3002 / xc_math::pow(C2944, 2) -
                             C2965 * -0.33 * C2965 * 2 * C2944 / xc_math::pow(C2944, 4);
        const double C3004 =
            6 * C2945 * xc_math::pow(C2966, 2) + 3 * xc_math::pow(C2945, 2) * C3003;
        const double C3005 = 4. * C3004;
        const double C3006 =
            (0.66 / C2944 - C2947) * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)));
        const double C3007 =
            (xc_math::sqrt(Pi) * xc_math::erf(C2944 / 0.66) + C3006) - 0.99 / C2944;
        const double C3008 = (1. - 2.64 * (C3007 + C2947) / (6. * C2943)) * C2921 *
                             xc_math::pow(rhoB, C2921 - 1) * 0.0042 * C2930;
        const double C3009 =
            (0.66 / C2944 - C2947) * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)));
        const double C3010 =
            (xc_math::sqrt(Pi) * xc_math::erf(C2944 / 0.66) + C3009) - 0.99 / C2944;
        const double C3011 = (1. - 2.64 * (C3010 + C2947) / (6. * C2943)) * 0.0042 * C2921 *
                             xc_math::pow(rhoB, C2921 - 1);
        const double C3012 = C2921 * (C2921 - 1) * xc_math::pow(rhoB, C2921 - 2) *
                             (C2929 / 2. + 0.0042 * C2930 / C2938);
        const double C3013 =
            (0.66 / C2944 - C2947) * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)));
        const double C3014 =
            (xc_math::sqrt(Pi) * xc_math::erf(C2944 / 0.66) + C3013) - 0.99 / C2944;
        const double C3017 =
            C2921 * xc_math::pow(rhoB, C2921 - 1) * (C2929 / 2. + 0.0042 * C2930 / C2938);
        const double C3018 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2));
        const double C3019 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) / xc_math::pow(C2944, 2);
        const double C3020 =
            (C3018 / (0.66 * xc_math::sqrt(Pi)) + C3019) - -0.99 / xc_math::pow(C2944, 2);
        const double C3022 =
            C2921 * xc_math::pow(rhoB, C2921 - 1) * (C2929 / 2. + 0.0042 * C2930 / C2938);
        const double C3023 = C3022 * 2.64 * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))));
        const double C3024 =
            C2921 * xc_math::pow(rhoB, C2921 - 1) * (C2929 / 2. + 0.0042 * C2930 / C2938);
        const double C3025 = (0.66 / C2944 - C2947) *
                             xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945;
        const double C3027 =
            C2921 * xc_math::pow(rhoB, C2921 - 1) * (C2929 / 2. + 0.0042 * C2930 / C2938);
        const double C3028 =
            (0.66 / C2944 - C2947) * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)));
        const double C3029 =
            (xc_math::sqrt(Pi) * xc_math::erf(C2944 / 0.66) + C3028) - 0.99 / C2944;
        const double C3031 =
            (0.66 / C2944 - C2947) * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)));
        const double C3032 =
            (xc_math::sqrt(Pi) * xc_math::erf(C2944 / 0.66) + C3031) - 0.99 / C2944;
        const double C3033 = (1. - 2.64 * (C3032 + C2947) / (6. * C2943)) *
                             xc_math::pow(rhoB, C2921) * 0.0042 * C2930;
        const double C3034 =
            (0.66 / C2944 - C2947) * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)));
        const double C3035 =
            (xc_math::sqrt(Pi) * xc_math::erf(C2944 / 0.66) + C3034) - 0.99 / C2944;
        const double C3036 = C3033 / xc_math::pow(C2938, 2) -
                             C2964 * 0. * (C3035 + C2947) / xc_math::pow(6. * C2943, 2);
        const double C3038 =
            C2921 * xc_math::pow(rhoB, C2921 - 1) * (C2929 / 2. + 0.0042 * C2930 / C2938);
        const double C3039 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2));
        const double C3040 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) / xc_math::pow(C2944, 2);
        const double C3041 =
            (C3039 / (0.66 * xc_math::sqrt(Pi)) + C3040) - -0.99 / xc_math::pow(C2944, 2);
        const double C3042 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2));
        const double C3043 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) / xc_math::pow(C2944, 2);
        const double C3044 =
            (C3042 / (0.66 * xc_math::sqrt(Pi)) + C3043) - -0.99 / xc_math::pow(C2944, 2);
        const double C3045 =
            C2953 * 0.0042 * xc_math::pow(rhoB, C2921) * 2.64 * C3044 / (6. * C2943 * C2938);
        const double C3046 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2));
        const double C3047 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) / xc_math::pow(C2944, 2);
        const double C3048 =
            (C3046 / (0.66 * xc_math::sqrt(Pi)) + C3047) - -0.99 / xc_math::pow(C2944, 2);
        const double C3049 = C2960 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 * 2.64 * C3048;
        const double C3050 = (C3038 * 2.64 * C3041 / (6. * C2943) + C3045) -
                             C3049 / (6. * C2943 * xc_math::pow(C2938, 2));
        const double C3051 = xc_math::pow(rhoB, C2921) * (C2929 / 2. + 0.0042 * C2930 / C2938);
        const double C3052 = -2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) * 2 * C2944;
        const double C3053 = -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * 2 * C2944;
        const double C3054 = xc_math::sqrt(Pi) * C3052 / (0.287496 * xc_math::sqrt(Pi)) -
                             C3053 / xc_math::pow(C2944, 4);
        const double C3055 = 2.64 * (C3054 - (- -1.98 * C2944) / xc_math::pow(C2944, 4));
        const double C3056 = xc_math::pow(rhoB, C2921) * (C2929 / 2. + 0.0042 * C2930 / C2938);
        const double C3057 =
            1.7424 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945;
        const double C3058 =
            xc_math::pow(C2944, 2) * xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943;
        const double C3059 =
            (C3050 + C2965 * C3051 * C3055 / (6. * C2943)) + C2966 * C3056 * C3057 / C3058;
        const double C3060 = xc_math::pow(rhoB, C2921) * (C2929 / 2. + 0.0042 * C2930 / C2938);
        const double C3061 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2));
        const double C3062 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) / xc_math::pow(C2944, 2);
        const double C3063 =
            (C3061 / (0.66 * xc_math::sqrt(Pi)) + C3062) - -0.99 / xc_math::pow(C2944, 2);
        const double C3064 =
            (0.66 / C2944 - C2947) * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)));
        const double C3065 =
            (xc_math::sqrt(Pi) * xc_math::erf(C2944 / 0.66) + C3064) - 0.99 / C2944;
        const double C3066 = C2964 * (C3060 * 0.1584e2 * C3063 + 0. * (C3065 + C2947));
        const double C3068 =
            C2921 * xc_math::pow(rhoB, C2921 - 1) * (C2929 / 2. + 0.0042 * C2930 / C2938);
        const double C3069 = C3068 * 2.64 * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))));
        const double C3070 = xc_math::pow(rhoB, C2921) * 2.64 *
                             (1 - xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))));
        const double C3071 = C3069 / (6. * C2943) + C2953 * 0.0042 * C3070 / (6. * C2943 * C2938);
        const double C3072 = xc_math::pow(rhoB, C2921) * 0.0042 * C2930 * 2.64 *
                             (1 - xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))));
        const double C3073 = C3071 - C2960 * C3072 / (6. * C2943 * xc_math::pow(C2938, 2));
        const double C3074 = xc_math::pow(rhoB, C2921) * (C2929 / 2. + 0.0042 * C2930 / C2938);
        const double C3075 = 2.64 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945;
        const double C3076 =
            C2966 * C3074 * C3075 / (xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943);
        const double C3077 = xc_math::pow(rhoB, C2921) * (C2929 / 2. + 0.0042 * C2930 / C2938);
        const double C3078 =
            C3077 * 0.1584e2 * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))));
        const double C3079 =
            (0.66 / C2944 - C2947) * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)));
        const double C3080 =
            (xc_math::sqrt(Pi) * xc_math::erf(C2944 / 0.66) + C3079) - 0.99 / C2944;
        const double C3081 = C2964 * (C3078 + 0. * (C3080 + C2947)) / xc_math::pow(6. * C2943, 2);
        const double C3082 =
            C2921 * xc_math::pow(rhoB, C2921 - 1) * (C2929 / 2. + 0.0042 * C2930 / C2938);
        const double C3083 = (0.66 / C2944 - C2947) *
                             xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945;
        const double C3084 =
            C3082 * -2.64 * C3083 / (xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943);
        const double C3085 = (0.66 / C2944 - C2947) *
                             xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945;
        const double C3086 = xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943 * C2938;
        const double C3087 = C2953 * 0.0042 * xc_math::pow(rhoB, C2921) * -2.64 * C3085 / C3086;
        const double C3088 = (0.66 / C2944 - C2947) *
                             xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945;
        const double C3089 = C2960 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 * -2.64 * C3088;
        const double C3090 =
            xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943 * xc_math::pow(C2938, 2);
        const double C3091 = xc_math::pow(rhoB, C2921) * (C2929 / 2. + 0.0042 * C2930 / C2938);
        const double C3092 =
            1.7424 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945;
        const double C3093 =
            xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * xc_math::pow(C2944, 2) * 6. * C2943;
        const double C3094 = ((C3084 + C3087) - C3089 / C3090) + C2965 * C3091 * C3092 / C3093;
        const double C3095 = xc_math::pow(rhoB, C2921) * (C2929 / 2. + 0.0042 * C2930 / C2938);
        const double C3096 = 2.64 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945;
        const double C3097 =
            C2968 * C3095 * C3096 / (xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943);
        const double C3098 = xc_math::pow(rhoB, C2921) * (C2929 / 2. + 0.0042 * C2930 / C2938);
        const double C3099 =
            C2945 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945;
        const double C3100 = -8. * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) +
                             8. * C3099 / xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3101 = C2966 * C3098 * -2.64 * (0.66 / C2944 - C2947) * C3100;
        const double C3102 = xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943 * C3101;
        const double C3103 = xc_math::pow(rhoB, C2921) * (C2929 / 2. + 0.0042 * C2930 / C2938);
        const double C3104 = (0.66 / C2944 - C2947) *
                             xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945;
        const double C3105 = 16. * C2945 * 4. * xc_math::pow(C2945, 2) * 6. * C2943;
        const double C3106 = C3102 - C2966 * C3103 * -2.64 * C3104 * C3105;
        const double C3107 =
            C3106 / xc_math::pow(xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943, 2);
        const double C3108 = xc_math::pow(rhoB, C2921) * (C2929 / 2. + 0.0042 * C2930 / C2938);
        const double C3109 = (0.66 / C2944 - C2947) *
                             xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945;
        const double C3110 =
            C3108 * -0.1584e2 * C3109 / xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3111 =
            (0.66 / C2944 - C2947) * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)));
        const double C3112 =
            (xc_math::sqrt(Pi) * xc_math::erf(C2944 / 0.66) + C3111) - 0.99 / C2944;
        const double C3113 = C2964 * (C3110 + 0. * (C3112 + C2947)) / xc_math::pow(6. * C2943, 2);
        const double C3115 =
            (0.66 / C2944 - C2947) * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)));
        const double C3116 =
            (xc_math::sqrt(Pi) * xc_math::erf(C2944 / 0.66) + C3115) - 0.99 / C2944;
        const double C3117 =
            xc_math::pow(rhoB, C2921) * 0.0042 * C2930 * 0.1584e2 * (C3116 + C2947);
        const double C3118 = C2960 * C3117 / (xc_math::pow(6. * C2943, 2) * xc_math::pow(C2938, 2));
        const double C3119 =
            (0.66 / C2944 - C2947) * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)));
        const double C3120 =
            (xc_math::sqrt(Pi) * xc_math::erf(C2944 / 0.66) + C3119) - 0.99 / C2944;
        const double C3121 =
            C2953 * 0.0042 * xc_math::pow(rhoB, C2921) * 0.1584e2 * (C3120 + C2947);
        const double C3122 =
            C2921 * xc_math::pow(rhoB, C2921 - 1) * (C2929 / 2. + 0.0042 * C2930 / C2938);
        const double C3123 =
            (0.66 / C2944 - C2947) * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)));
        const double C3124 =
            (xc_math::sqrt(Pi) * xc_math::erf(C2944 / 0.66) + C3123) - 0.99 / C2944;
        const double C3125 = C3122 * 0.1584e2 * (C3124 + C2947) / xc_math::pow(6. * C2943, 2);
        const double C3126 = C3118 - (C3121 / (xc_math::pow(6. * C2943, 2) * C2938) + C3125);
        const double C3127 = xc_math::pow(rhoB, C2921) * (C2929 / 2. + 0.0042 * C2930 / C2938);
        const double C3128 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2));
        const double C3129 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) / xc_math::pow(C2944, 2);
        const double C3130 =
            (C3128 / (0.66 * xc_math::sqrt(Pi)) + C3129) - -0.99 / xc_math::pow(C2944, 2);
        const double C3131 = 6. * C2965 * C3127 * 2.64 * C3130 / xc_math::pow(6. * C2943, 2);
        const double C3132 = xc_math::pow(rhoB, C2921) * (C2929 / 2. + 0.0042 * C2930 / C2938);
        const double C3133 = C3132 * 2.64 * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))));
        const double C3134 = (C3126 - C3131) - 6. * C2968 * C3133 / xc_math::pow(6. * C2943, 2);
        const double C3135 = xc_math::pow(rhoB, C2921) * (C2929 / 2. + 0.0042 * C2930 / C2938);
        const double C3136 = (0.66 / C2944 - C2947) *
                             xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945;
        const double C3137 =
            C2966 * C3135 * -2.64 * C3136 * 6. * xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3138 =
            C3137 / xc_math::pow(xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943, 2);
        const double C3139 =
            (0.66 / C2944 - C2947) * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)));
        const double C3140 =
            (xc_math::sqrt(Pi) * xc_math::erf(C2944 / 0.66) + C3139) - 0.99 / C2944;
        const double C3141 = xc_math::pow(rhoB, C2921) * (C2929 / 2. + 0.0042 * C2930 / C2938);
        const double C3142 =
            (0.66 / C2944 - C2947) * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)));
        const double C3143 =
            (xc_math::sqrt(Pi) * xc_math::erf(C2944 / 0.66) + C3142) - 0.99 / C2944;
        const double C3144 = C2964 * C3141 * 0.1584e2 * (C3143 + C2947) * 72. * C2943;
        const double C3145 = xc_math::pow(6. * C2943, 2) * C2964 * 0. * (C3140 + C2947) - C3144;
        const double C3147 =
            (0.66 / C2944 - C2947) * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)));
        const double C3148 =
            (xc_math::sqrt(Pi) * xc_math::erf(C2944 / 0.66) + C3147) - 0.99 / C2944;
        const double C3149 =
            (1. - 2.64 * (C3148 + C2947) / (6. * C2943)) * 0.0042 * xc_math::pow(rhoB, C2921);
        const double C3150 =
            (0.66 / C2944 - C2947) * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)));
        const double C3151 =
            (xc_math::sqrt(Pi) * xc_math::erf(C2944 / 0.66) + C3150) - 0.99 / C2944;
        const double C3152 = (1. - 2.64 * (C3151 + C2947) / (6. * C2943)) * 0.0042 * C2921 *
                             xc_math::pow(rhoB, C2921 - 1);
        const double C3153 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2));
        const double C3154 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) / xc_math::pow(C2944, 2);
        const double C3155 =
            (C3153 / (0.66 * xc_math::sqrt(Pi)) + C3154) - -0.99 / xc_math::pow(C2944, 2);
        const double C3156 =
            C2965 * 2.64 * C3155 * 0.0042 * xc_math::pow(rhoB, C2921) / (C2938 * 6. * C2943);
        const double C3157 = (C2960 * C3149 / xc_math::pow(C2938, 2) - C3152 / C2938) + C3156;
        const double C3158 = (1 - xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)))) * 0.0042 *
                             xc_math::pow(rhoB, C2921);
        const double C3159 = C3157 + C2968 * 2.64 * C3158 / (C2938 * 6. * C2943);
        const double C3160 = (0.66 / C2944 - C2947) *
                             xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945;
        const double C3161 = C2938 * xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943;
        const double C3162 = C2966 * -2.64 * C3160 * 0.0042 * xc_math::pow(rhoB, C2921) / C3161;
        const double C3163 =
            (0.66 / C2944 - C2947) * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)));
        const double C3164 =
            (xc_math::sqrt(Pi) * xc_math::erf(C2944 / 0.66) + C3163) - 0.99 / C2944;
        const double C3165 =
            C2964 * 0.1584e2 * (C3164 + C2947) * 0.0042 * xc_math::pow(rhoB, C2921);
        const double C3166 = (C3159 + C3162) - C3165 / (C2938 * xc_math::pow(6. * C2943, 2));
        const double C3167 =
            (0.66 / C2944 - C2947) * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)));
        const double C3168 =
            (xc_math::sqrt(Pi) * xc_math::erf(C2944 / 0.66) + C3167) - 0.99 / C2944;
        const double C3169 = (1. - 2.64 * (C3168 + C2947) / (6. * C2943)) *
                             xc_math::pow(rhoB, C2921) * 0.0042 * C2930;
        const double C3170 = (-C2960 * C3169 * 2 * C2938) / xc_math::pow(C2938, 4);
        const double C3171 =
            (0.66 / C2944 - C2947) * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)));
        const double C3172 =
            (xc_math::sqrt(Pi) * xc_math::erf(C2944 / 0.66) + C3171) - 0.99 / C2944;
        const double C3173 = (1. - 2.64 * (C3172 + C2947) / (6. * C2943)) * C2921 *
                             xc_math::pow(rhoB, C2921 - 1) * 0.0042 * C2930;
        const double C3174 =
            (0.66 / C2944 - C2947) * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)));
        const double C3175 =
            (xc_math::sqrt(Pi) * xc_math::erf(C2944 / 0.66) + C3174) - 0.99 / C2944;
        const double C3176 =
            (1. - 2.64 * (C3175 + C2947) / (6. * C2943)) * 0.0042 * xc_math::pow(rhoB, C2921);
        const double C3177 =
            (-C3173) / xc_math::pow(C2938, 2) - C2953 * C3176 / xc_math::pow(C2938, 2);
        const double C3178 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2));
        const double C3179 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) / xc_math::pow(C2944, 2);
        const double C3180 =
            (C3178 / (0.66 * xc_math::sqrt(Pi)) + C3179) - -0.99 / xc_math::pow(C2944, 2);
        const double C3181 = C2965 * -2.64 * C3180 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930;
        const double C3182 = (C3170 - C3177) + C3181 / (xc_math::pow(C2938, 2) * 6. * C2943);
        const double C3183 = (1 - xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)))) *
                             xc_math::pow(rhoB, C2921) * 0.0042 * C2930;
        const double C3184 = C2968 * -2.64 * C3183 / (xc_math::pow(C2938, 2) * 6. * C2943);
        const double C3185 = (0.66 / C2944 - C2947) *
                             xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945;
        const double C3186 = C2966 * 2.64 * C3185 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930;
        const double C3187 =
            xc_math::pow(C2938, 2) * xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943;
        const double C3188 =
            (0.66 / C2944 - C2947) * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)));
        const double C3189 =
            (xc_math::sqrt(Pi) * xc_math::erf(C2944 / 0.66) + C3188) - 0.99 / C2944;
        const double C3190 =
            -0.1584e2 * (C3189 + C2947) * xc_math::pow(rhoB, C2921) * 0.0042 * C2930;
        const double C3191 = C2964 * C3190 / (xc_math::pow(C2938, 2) * xc_math::pow(6. * C2943, 2));
        const double C3193 =
            (0.66 / C2944 - C2947) * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)));
        const double C3194 =
            (xc_math::sqrt(Pi) * xc_math::erf(C2944 / 0.66) + C3193) - 0.99 / C2944;
        const double C3195 =
            (1. - 2.64 * (C3194 + C2947) / (6. * C2943)) * 0.0042 * xc_math::pow(rhoB, C2921);
        const double C3196 =
            (0.66 / C2944 - C2947) * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)));
        const double C3197 =
            (xc_math::sqrt(Pi) * xc_math::erf(C2944 / 0.66) + C3196) - 0.99 / C2944;
        const double C3198 =
            C3195 / C2938 + C2964 * 0. * (C3197 + C2947) / xc_math::pow(6. * C2943, 2);
        const double C3199 = xc_math::pow(rhoB, C2921) * (C2929 / 2. + 0.0042 * C2930 / C2938);
        const double C3200 = xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2));
        const double C3201 =
            -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) / xc_math::pow(C2944, 2);
        const double C3202 =
            (C3200 / (0.66 * xc_math::sqrt(Pi)) + C3201) - -0.99 / xc_math::pow(C2944, 2);
        const double C3203 =
            (0.66 / C2944 - C2947) * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)));
        const double C3204 =
            (xc_math::sqrt(Pi) * xc_math::erf(C2944 / 0.66) + C3203) - 0.99 / C2944;
        const double C3205 = C3199 * 2.64 * C3202 / (6. * C2943) -
                             C2964 * 0. * (C3204 + C2947) / xc_math::pow(6. * C2943, 2);
        const double C3206 = xc_math::pow(rhoB, C2921) * (C2929 / 2. + 0.0042 * C2930 / C2938);
        const double C3207 = C3206 * 2.64 * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))));
        const double C3208 =
            (0.66 / C2944 - C2947) * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)));
        const double C3209 =
            (xc_math::sqrt(Pi) * xc_math::erf(C2944 / 0.66) + C3208) - 0.99 / C2944;
        const double C3210 =
            C3207 / (6. * C2943) - C2964 * 0. * (C3209 + C2947) / xc_math::pow(6. * C2943, 2);
        const double C3212 = xc_math::pow(rhoB, C2921) * (C2929 / 2. + 0.0042 * C2930 / C2938);
        const double C3213 = (0.66 / C2944 - C2947) *
                             xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945;
        const double C3214 =
            C3212 * -2.64 * C3213 / (xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943);
        const double C3215 =
            (0.66 / C2944 - C2947) * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)));
        const double C3216 =
            (xc_math::sqrt(Pi) * xc_math::erf(C2944 / 0.66) + C3215) - 0.99 / C2944;
        const double C3217 = C3214 - C2964 * 0. * (C3216 + C2947) / xc_math::pow(6. * C2943, 2);
        const double C3218 =
            (0.66 / C2944 - C2947) * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)));
        const double C3219 =
            (xc_math::sqrt(Pi) * xc_math::erf(C2944 / 0.66) + C3218) - 0.99 / C2944;
        const double C3220 = xc_math::pow(rhoB, C2921) * (C2929 / 2. + 0.0042 * C2930 / C2938);
        const double C3221 =
            (0.66 / C2944 - C2947) * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)));
        const double C3222 =
            (xc_math::sqrt(Pi) * xc_math::erf(C2944 / 0.66) + C3221) - 0.99 / C2944;
        const double C3223 = C2964 * 0. * (C3219 + C2947) + C3220 * 0.1584e2 * (C3222 + C2947);
        const double C3263 = C2920 * (C2920 - 1) * (C2920 - 2) * xc_math::pow(C2919, C2920 - 3) *
                             xc_math::pow(C2949, 2) * C2949;
        const double C3264 = C2921 * (C2921 - 1) * (C2921 - 2) * xc_math::pow(C2919, C2921 - 3) *
                             xc_math::pow(C2949, 2) * C2949;
        const double C3265 =
            (C3226 *
                 (C2951 * xc_math::sqrt(sigmaBb + SigmaGuard) * 2 * C2926 +
                  C2951 * xc_math::sqrt(sigmaBb + SigmaGuard) * 2 * C2926) /
                 xc_math::pow(C2926, 4) +
             ((xc_math::pow(C2926, 4) * C2951 * 2 * C2951 * xc_math::sqrt(sigmaBb + SigmaGuard) -
               C2951 * C2951 * xc_math::sqrt(sigmaBb + SigmaGuard) * 2 * C2926 * 4 *
                   xc_math::pow(C2926, 3)) /
                  xc_math::pow(C2926, 8) -
              (-C2988 * xc_math::sqrt(sigmaBb + SigmaGuard) * 2 * C2926) / xc_math::pow(C2926, 4)) *
                 C2951) -
            C3264 * xc_math::sqrt(sigmaBb + SigmaGuard) / xc_math::pow(C2926, 2);
        const double C3266 = (4 * C2952 * C3227 + 2 * C2989 * C2952) + 2 * C2927 * C3265;
        const double C3267 = 0.0084 * C3266;
        const double C3268 = C3266;
        const double C3269 =
            ((C3265 + C3268 / (2 * xc_math::sqrt(C2932))) +
             ((-C2992 / xc_math::sqrt(C2932)) / xc_math::pow(2 * xc_math::sqrt(C2932), 2) -
              (-xc_math::pow(C2955, 2) *
               (4 * C2932 / xc_math::sqrt(C2932) +
                xc_math::pow(2 * xc_math::sqrt(C2932), 2) / (2 * xc_math::sqrt(C2932)))) /
                  xc_math::pow(xc_math::sqrt(C2932) * xc_math::pow(2 * xc_math::sqrt(C2932), 2),
                               2)) *
                 C2955) -
            C3230 * 2 * C2955 / (xc_math::sqrt(C2932) * xc_math::pow(2 * xc_math::sqrt(C2932), 2));
        const double C3270 =
            (C3269 / C2934 + ((-C2993) / xc_math::pow(C2934, 2) -
                              (-xc_math::pow(C2956, 2) * 2 * C2934) / xc_math::pow(C2934, 4)) *
                                 C2956) -
            C3231 * 2 * C2956 / xc_math::pow(C2934, 2);
        const double C3271 = C2923 * C3270;
        const double C3272 =
            ((((C3271 / C2926 + ((((C2958 * 2 * C2926 / xc_math::pow(C2926, 4) -
                                    (C2951 * C2936 * 2 * C2926 * 4 * xc_math::pow(C2926, 3) -
                                     xc_math::pow(C2926, 4) * 2 * C2951 * C2936) /
                                        xc_math::pow(C2926, 8)) *
                                       C2951 -
                                   C2995 / xc_math::pow(C2926, 2)) -
                                  (-C2988 * C2936 * 2 * C2926) / xc_math::pow(C2926, 4)) -
                                 (-C2958 * C2951 * 2 * C2926) / xc_math::pow(C2926, 4)) *
                                    C2951) +
               ((-C2951) / xc_math::pow(C2926, 2) - C2951 / xc_math::pow(C2926, 2)) * C3233) +
              ((((-C2958) / xc_math::pow(C2926, 2) -
                 (-C2951 * C2936 * 2 * C2926) / xc_math::pow(C2926, 4)) +
                C2951 * C2936 * 2 * C2926 / xc_math::pow(C2926, 4)) -
               C2958 / xc_math::pow(C2926, 2)) *
                  C3226) +
             (2 * C2926 * xc_math::pow(C2951, 2) / xc_math::pow(C2926, 4) -
              C2988 / xc_math::pow(C2926, 2)) *
                 C2958) -
            C3264 * C2936 / xc_math::pow(C2926, 2);
        const double C3273 = C3272;
        const double C3274 =
            ((((C3267 / C2938 + ((((C2954 * 2 * C2938 / xc_math::pow(C2938, 4) -
                                    (C2960 * C2931 * 2 * C2938 * 4 * xc_math::pow(C2938, 3) -
                                     xc_math::pow(C2938, 4) * 2 * C2960 * C2931) /
                                        xc_math::pow(C2938, 8)) *
                                       C2960 -
                                   C2991 / xc_math::pow(C2938, 2)) -
                                  (-C2997 * C2931 * 2 * C2938) / xc_math::pow(C2938, 4)) -
                                 (-C2954 * C2960 * 2 * C2938) / xc_math::pow(C2938, 4)) *
                                    C2960) +
               ((-C2960) / xc_math::pow(C2938, 2) - C2960 / xc_math::pow(C2938, 2)) * C3229) +
              ((((-C2954) / xc_math::pow(C2938, 2) -
                 (-C2960 * C2931 * 2 * C2938) / xc_math::pow(C2938, 4)) +
                C2960 * C2931 * 2 * C2938 / xc_math::pow(C2938, 4)) -
               C2954 / xc_math::pow(C2938, 2)) *
                  C3235) +
             (2 * C2938 * xc_math::pow(C2960, 2) / xc_math::pow(C2938, 4) -
              C2997 / xc_math::pow(C2938, 2)) *
                 C2954) -
            C3273 * C2931 / xc_math::pow(C2938, 2);
        const double C3275 = C3274;
        const double C3276 = (C3237 * (C2962 * C2918 * 2 * C2940 + C2962 * C2918 * 2 * C2940) /
                                  xc_math::pow(C2940, 4) +
                              ((xc_math::pow(C2940, 4) * C2962 * 2 * C2962 * C2918 -
                                C2962 * C2962 * C2918 * 2 * C2940 * 4 * xc_math::pow(C2940, 3)) /
                                   xc_math::pow(C2940, 8) -
                               (-C2999 * C2918 * 2 * C2940) / xc_math::pow(C2940, 4)) *
                                  C2962) -
                             C3275 * C2918 / xc_math::pow(C2940, 2);
        const double C3277 =
            ((((C3276 * C2925 / (2 * xc_math::sqrt(C2941)) +
                (C3000 / (2 * xc_math::sqrt(C2941)) -
                 xc_math::pow(C2963, 2) /
                     (xc_math::sqrt(C2941) * xc_math::pow(2 * xc_math::sqrt(C2941), 2))) *
                    C2950) +
               C3225 * C2963 / xc_math::sqrt(C2941)) +
              (C2950 / (2 * xc_math::sqrt(C2941)) +
               ((C2950 / (2 * xc_math::sqrt(C2941)) -
                 C2963 * C2925 /
                     (xc_math::sqrt(C2941) * xc_math::pow(2 * xc_math::sqrt(C2941), 2))) -
                C2963 * C2925 /
                    (xc_math::sqrt(C2941) * xc_math::pow(2 * xc_math::sqrt(C2941), 2)))) *
                  C3238) +
             ((((-C2950 / xc_math::sqrt(C2941)) / xc_math::pow(2 * xc_math::sqrt(C2941), 2) -
                (-C2963 * C2925 *
                 (4 * C2941 / xc_math::sqrt(C2941) +
                  xc_math::pow(2 * xc_math::sqrt(C2941), 2) / (2 * xc_math::sqrt(C2941)))) /
                    xc_math::pow(xc_math::sqrt(C2941) * xc_math::pow(2 * xc_math::sqrt(C2941), 2),
                                 2)) *
                   C2963 -
               (C3000 * C2925 + C2950 * C2963) /
                   (xc_math::sqrt(C2941) * xc_math::pow(2 * xc_math::sqrt(C2941), 2))) +
              C2987 / (2 * xc_math::sqrt(C2941))) *
                 C2963) +
            xc_math::sqrt(C2941) * C3263;
        const double C3278 = 2. * C3277;
        const double C3279 =
            (-0.33 * C3278 / xc_math::pow(C2944, 2) +
             ((- -0.33 * C3002 * 2 * C2944) / xc_math::pow(C2944, 4) -
              (xc_math::pow(C2944, 4) * -0.66 * xc_math::pow(C2965, 2) -
               C2965 * -0.33 * C2965 * 2 * C2944 * 4 * xc_math::pow(C2944, 3)) /
                  xc_math::pow(C2944, 8)) *
                 C2965) -
            C3240 * (C2965 * -0.66 * C2944 - 0.33 * C2965 * 2 * C2944) / xc_math::pow(C2944, 4);
        const double C3280 = ((6 * xc_math::pow(C2966, 2) + 6 * C2945 * C3003) * C2966 +
                              6 * C2945 * 2 * C2966 * C3241) +
                             3 * xc_math::pow(C2945, 2) * C3279;
        const double C3281 = 4. * C3280;
        const double C3282 = (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) /
                                  xc_math::pow(C2944, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * C2968) -
                             C2966 * (0.66 / C2944 - C2947) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3283 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C2944, 2)) *
                                 C2965 +
                             C3282;
        const double C3284 = ((((1. - 2.64 * (C3007 + C2947) / (6. * C2943)) * C2921 * (C2921 - 1) *
                                    xc_math::pow(rhoB, C2921 - 2) * 0.0042 * C2930 +
                                C3283 * -2.64 * C2921 * xc_math::pow(rhoB, C2921 - 1) * 0.0042 *
                                    C2930 / (6. * C2943)) +
                               C2968 * -2.64 * C2921 * xc_math::pow(rhoB, C2921 - 1) * 0.0042 *
                                   C2930 / (6. * C2943)) +
                              C2964 * C2921 * xc_math::pow(rhoB, C2921 - 1) * 0.0042 * C2930 *
                                  0.1584e2 * (C3007 + C2947) / xc_math::pow(6. * C2943, 2)) +
                             (1. - 2.64 * (C3007 + C2947) / (6. * C2943)) * 0.0042 * C2921 *
                                 xc_math::pow(rhoB, C2921 - 1) * C2953;
        const double C3285 = (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) /
                                  xc_math::pow(C2944, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * C2968) -
                             C2966 * (0.66 / C2944 - C2947) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3286 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C2944, 2)) *
                                 C2965 +
                             C3285;
        const double C3287 =
            (((1. - 2.64 * (C3010 + C2947) / (6. * C2943)) * 0.0042 * C2921 * (C2921 - 1) *
                  xc_math::pow(rhoB, C2921 - 2) +
              C3286 * -0.011088 * C2921 * xc_math::pow(rhoB, C2921 - 1) / (6. * C2943)) +
             C2968 * -0.011088 * C2921 * xc_math::pow(rhoB, C2921 - 1) / (6. * C2943)) +
            C2964 * 0.0042 * C2921 * xc_math::pow(rhoB, C2921 - 1) * 0.1584e2 * (C3010 + C2947) /
                xc_math::pow(6. * C2943, 2);
        const double C3288 =
            (C2921 * (C2921 - 1) * (C2921 - 2) * xc_math::pow(rhoB, C2921 - 3) *
                 (C2929 / 2. + 0.0042 * C2930 / C2938) +
             C2953 * 0.0042 * C2921 * (C2921 - 1) * xc_math::pow(rhoB, C2921 - 2) / C2938) -
            C2960 * C2921 * (C2921 - 1) * xc_math::pow(rhoB, C2921 - 2) * 0.0042 * C2930 /
                xc_math::pow(C2938, 2);
        const double C3289 = (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) /
                                  xc_math::pow(C2944, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * C2968) -
                             C2966 * (0.66 / C2944 - C2947) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3290 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C2944, 2)) *
                                 C2965 +
                             C3289;
        const double C3291 =
            (((1. - 2.64 * (C3014 + C2947) / (6. * C2943)) * C3288 +
              C3290 * -2.64 * C3012 / (6. * C2943)) +
             C2968 * -2.64 * C3012 / (6. * C2943)) +
            C2964 * C3012 * 0.1584e2 * (C3014 + C2947) / xc_math::pow(6. * C2943, 2);
        const double C3292 = ((((C3235 * C3008 + C3284 * C2960) / xc_math::pow(C2938, 2) +
                                ((-C2960 * C3008 * 2 * C2938) / xc_math::pow(C2938, 4) -
                                 (-C2953 * C3011) / xc_math::pow(C2938, 2)) *
                                    C2960) -
                               C3228 * C3011 / C2938) -
                              C3287 * C2953 / C2938) -
                             C3291;
        const double C3293 =
            (C2921 * (C2921 - 1) * xc_math::pow(rhoB, C2921 - 2) *
                 (C2929 / 2. + 0.0042 * C2930 / C2938) +
             C2953 * 0.0042 * C2921 * xc_math::pow(rhoB, C2921 - 1) / C2938) -
            C2960 * C2921 * xc_math::pow(rhoB, C2921 - 1) * 0.0042 * C2930 / xc_math::pow(C2938, 2);
        const double C3294 = C2965 * xc_math::sqrt(Pi) * -2 *
                             xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) * 2 * C2944 / 0.4356;
        const double C3295 =
            C2966 * 0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                (xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * xc_math::pow(C2944, 2)) -
            C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * 2 * C2944 /
                xc_math::pow(C2944, 4);
        const double C3296 = (C3294 / (0.66 * xc_math::sqrt(Pi)) + C3295) +
                             C2965 * -1.98 * C2944 / xc_math::pow(C2944, 4);
        const double C3297 =
            (((C3292 + C3240 * C3017 * 2.64 * C3020 / (6. * C2943)) +
              C3293 * C2965 * 2.64 * C3020 / (6. * C2943)) +
             C3296 * C2965 * 2.64 * C3017 / (6. * C2943)) -
            C2964 * 6. * C2965 * C3017 * 2.64 * C3020 / xc_math::pow(6. * C2943, 2);
        const double C3298 =
            (C2921 * (C2921 - 1) * xc_math::pow(rhoB, C2921 - 2) *
                 (C2929 / 2. + 0.0042 * C2930 / C2938) +
             C2953 * 0.0042 * C2921 * xc_math::pow(rhoB, C2921 - 1) / C2938) -
            C2960 * C2921 * xc_math::pow(rhoB, C2921 - 1) * 0.0042 * C2930 / xc_math::pow(C2938, 2);
        const double C3299 =
            2.64 * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)))) * C3298 +
            C2966 * C3022 * 2.64 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3300 =
            (C2921 * (C2921 - 1) * xc_math::pow(rhoB, C2921 - 2) *
                 (C2929 / 2. + 0.0042 * C2930 / C2938) +
             C2953 * 0.0042 * C2921 * xc_math::pow(rhoB, C2921 - 1) / C2938) -
            C2960 * C2921 * xc_math::pow(rhoB, C2921 - 1) * 0.0042 * C2930 / xc_math::pow(C2938, 2);
        const double C3301 =
            (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                 xc_math::pow(C2944, 2) -
             xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 * C2968) +
            (0.66 / C2944 - C2947) *
                (-8. * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) +
                 8. * C2945 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                     xc_math::pow(4. * xc_math::pow(C2945, 2), 2)) *
                C2966;
        const double C3302 =
            (((C3241 * C3024 * -2.64 * C3025 + C3300 * C2966 * -2.64 * C3025) +
              C3301 * C2966 * -2.64 * C3024) /
                 (xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943) -
             C2966 * C2966 * C3024 * -2.64 * C3025 * 16. * C2945 * 4. * xc_math::pow(C2945, 2) *
                 6. * C2943 /
                 xc_math::pow(xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943, 2)) -
            C2964 * C2966 * C3024 * -2.64 * C3025 * 6. *
                xc_math::pow(4. * xc_math::pow(C2945, 2), 2) /
                xc_math::pow(xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943, 2);
        const double C3303 =
            (C2921 * (C2921 - 1) * xc_math::pow(rhoB, C2921 - 2) *
                 (C2929 / 2. + 0.0042 * C2930 / C2938) +
             C2953 * 0.0042 * C2921 * xc_math::pow(rhoB, C2921 - 1) / C2938) -
            C2960 * C2921 * xc_math::pow(rhoB, C2921 - 1) * 0.0042 * C2930 / xc_math::pow(C2938, 2);
        const double C3304 = (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) /
                                  xc_math::pow(C2944, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * C2968) -
                             C2966 * (0.66 / C2944 - C2947) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3305 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C2944, 2)) *
                                 C2965 +
                             C3304;
        const double C3306 =
            ((((C2964 * 0. * (C3029 + C2947) +
                C3239 * (C2964 * 0. * (C3029 + C2947) + C3027 * 0.1584e2 * (C3029 + C2947))) +
               C3303 * C2964 * 0.1584e2 * (C3029 + C2947)) +
              C3305 * C2964 * (0.1584e2 * C3027 + 0. * (C3029 + C2947))) +
             C2968 * C2964 * (0.1584e2 * C3027 + 0. * (C3029 + C2947))) /
                xc_math::pow(6. * C2943, 2) +
            C2964 *
                (xc_math::pow(6. * C2943, 2) * C2964 * 0. * (C3029 + C2947) -
                 C2964 * C3027 * 0.1584e2 * (C3029 + C2947) * 72. * C2943) /
                xc_math::pow(6. * C2943, 4);
        const double C3307 = (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) /
                                  xc_math::pow(C2944, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * C2968) -
                             C2966 * (0.66 / C2944 - C2947) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3308 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C2944, 2)) *
                                 C2965 +
                             C3307;
        const double C3309 =
            ((((1. - 2.64 * (C3032 + C2947) / (6. * C2943)) * C2921 *
                   xc_math::pow(rhoB, C2921 - 1) * 0.0042 * C2930 +
               C3308 * -2.64 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 / (6. * C2943)) +
              C2968 * -2.64 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 / (6. * C2943)) +
             C2964 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 * 0.1584e2 * (C3032 + C2947) /
                 xc_math::pow(6. * C2943, 2)) +
            (1. - 2.64 * (C3032 + C2947) / (6. * C2943)) * 0.0042 * xc_math::pow(rhoB, C2921) *
                C2953;
        const double C3310 = (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) /
                                  xc_math::pow(C2944, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * C2968) -
                             C2966 * (0.66 / C2944 - C2947) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3311 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C2944, 2)) *
                                 C2965 +
                             C3310;
        const double C3312 =
            ((((((1 / xc_math::pow(C2938, 2) - 0. * (C3035 + C2947) / xc_math::pow(6. * C2943, 2)) *
                     C3309 -
                 0. * (C3035 + C2947) / xc_math::pow(6. * C2943, 2)) +
                ((-C3033 * 2 * C2938) / xc_math::pow(C2938, 4) -
                 0. * (C3035 + C2947) / xc_math::pow(6. * C2943, 2)) *
                    C2960) -
               C3239 * 0. * (C3035 + C2947) / xc_math::pow(6. * C2943, 2)) -
              C3311 * 0. * (C3035 + C2947) / xc_math::pow(6. * C2943, 2)) -
             C2968 * 0. * (C3035 + C2947) / xc_math::pow(6. * C2943, 2)) -
            C2964 *
                (xc_math::pow(6. * C2943, 2) * 0. * (C3035 + C2947) -
                 C2964 * 0. * (C3035 + C2947) * 72. * C2943) /
                xc_math::pow(6. * C2943, 4);
        const double C3313 =
            ((((((C3297 + C3243 * C3023 / (6. * C2943)) + C3299 * C2968 / (6. * C2943)) -
                C2964 * 6. * C2968 * C3023 / xc_math::pow(6. * C2943, 2)) +
               C3302) -
              C3306) +
             C2997 * C3312) +
            C3036 * C3273;
        const double C3314 =
            (C2921 * (C2921 - 1) * xc_math::pow(rhoB, C2921 - 2) *
                 (C2929 / 2. + 0.0042 * C2930 / C2938) +
             C2953 * 0.0042 * C2921 * xc_math::pow(rhoB, C2921 - 1) / C2938) -
            C2960 * C2921 * xc_math::pow(rhoB, C2921 - 1) * 0.0042 * C2930 / xc_math::pow(C2938, 2);
        const double C3315 = C2965 * xc_math::sqrt(Pi) * -2 *
                             xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) * 2 * C2944 / 0.4356;
        const double C3316 =
            C2966 * 0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                (xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * xc_math::pow(C2944, 2)) -
            C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * 2 * C2944 /
                xc_math::pow(C2944, 4);
        const double C3317 = (C3315 / (0.66 * xc_math::sqrt(Pi)) + C3316) +
                             C2965 * -1.98 * C2944 / xc_math::pow(C2944, 4);
        const double C3318 = C2965 * xc_math::sqrt(Pi) * -2 *
                             xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) * 2 * C2944 / 0.4356;
        const double C3319 =
            C2966 * 0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                (xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * xc_math::pow(C2944, 2)) -
            C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * 2 * C2944 /
                xc_math::pow(C2944, 4);
        const double C3320 = (C3318 / (0.66 * xc_math::sqrt(Pi)) + C3319) +
                             C2965 * -1.98 * C2944 / xc_math::pow(C2944, 4);
        const double C3321 =
            (((C2953 * 0.0042 * C2921 * xc_math::pow(rhoB, C2921 - 1) * 2.64 * C3044 +
               C3228 * 0.0042 * xc_math::pow(rhoB, C2921) * 2.64 * C3044) +
              C3320 * C2953 * 0.011088 * xc_math::pow(rhoB, C2921)) /
                 (6. * C2943 * C2938) -
             C2964 * C2953 * 0.0042 * xc_math::pow(rhoB, C2921) * 2.64 * C3044 * 6. * C2938 /
                 xc_math::pow(6. * C2943 * C2938, 2)) -
            C2960 * C2953 * 0.0042 * xc_math::pow(rhoB, C2921) * 2.64 * C3044 * 6. * C2943 /
                xc_math::pow(6. * C2943 * C2938, 2);
        const double C3322 = C2965 * xc_math::sqrt(Pi) * -2 *
                             xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) * 2 * C2944 / 0.4356;
        const double C3323 =
            C2966 * 0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                (xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * xc_math::pow(C2944, 2)) -
            C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * 2 * C2944 /
                xc_math::pow(C2944, 4);
        const double C3324 = (C3322 / (0.66 * xc_math::sqrt(Pi)) + C3323) +
                             C2965 * -1.98 * C2944 / xc_math::pow(C2944, 4);
        const double C3325 =
            ((C2960 * C2921 * xc_math::pow(rhoB, C2921 - 1) * 0.0042 * C2930 * 2.64 * C3048 +
              xc_math::pow(rhoB, C2921) * 0.0042 * C2930 * 2.64 * C3048 * C3235) +
             C2960 * 0.0042 * xc_math::pow(rhoB, C2921) * 2.64 * C3048 * C2953) +
            C2960 * 2.64 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 * C3324;
        const double C3326 = ((((C3314 * 2.64 * C3041 + C3317 * 2.64 * C3038) / (6. * C2943) +
                                ((-6. * C3038 * 2.64 * C3041) / xc_math::pow(6. * C2943, 2) -
                                 (-C3049 * 6. * xc_math::pow(C2938, 2)) /
                                     xc_math::pow(6. * C2943 * xc_math::pow(C2938, 2), 2)) *
                                    C2964) +
                               C3321) -
                              C3325 / (6. * C2943 * xc_math::pow(C2938, 2))) +
                             C2960 * C3049 * 6. * C2943 * 2 * C2938 /
                                 xc_math::pow(6. * C2943 * xc_math::pow(C2938, 2), 2);
        const double C3327 =
            (C2921 * xc_math::pow(rhoB, C2921 - 1) * (C2929 / 2. + 0.0042 * C2930 / C2938) +
             C2953 * 0.0042 * xc_math::pow(rhoB, C2921) / C2938) -
            C2960 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 / xc_math::pow(C2938, 2);
        const double C3328 =
            -2 *
            (2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) -
             2 * C2944 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) * 2 * C2944 / 0.4356) *
            C2965;
        const double C3329 = C2966 * 1.32 * C2944 *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2) -
                             1.32 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * C2965;
        const double C3330 = (C3328 * xc_math::sqrt(Pi) / (0.287496 * xc_math::sqrt(Pi)) -
                              C3329 / xc_math::pow(C2944, 4)) +
                             C2965 * C3053 * 4 * xc_math::pow(C2944, 3) / xc_math::pow(C2944, 8);
        const double C3331 = 2.64 * C3330 + C2965 * -2.64 *
                                                (1.98 * xc_math::pow(C2944, 4) -
                                                 1.98 * C2944 * 4 * xc_math::pow(C2944, 3)) /
                                                xc_math::pow(C2944, 8);
        const double C3332 =
            (C2921 * xc_math::pow(rhoB, C2921 - 1) * (C2929 / 2. + 0.0042 * C2930 / C2938) +
             C2953 * 0.0042 * xc_math::pow(rhoB, C2921) / C2938) -
            C2960 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 / xc_math::pow(C2938, 2);
        const double C3333 = 1.7424 *
                             (-8. * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) +
                              8. * C2945 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. *
                                  C2945 / xc_math::pow(4. * xc_math::pow(C2945, 2), 2)) *
                             C2966;
        const double C3334 =
            (2 * C2944 * xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943 * C2965 +
             xc_math::pow(C2944, 2) * 16. * C2945 * 4. * xc_math::pow(C2945, 2) * 6. * C2943 *
                 C2966) +
            xc_math::pow(C2944, 2) * 6. * xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * C2964;
        const double C3335 = (((((((C3326 + C3240 * C3051 * C3055 / (6. * C2943)) +
                                   C3327 * C2965 * C3055 / (6. * C2943)) +
                                  C3331 * C2965 * C3051 / (6. * C2943)) -
                                 C2964 * 6. * C2965 * C3051 * C3055 / xc_math::pow(6. * C2943, 2)) +
                                C3241 * C3056 * C3057 / C3058) +
                               C3332 * C2966 * C3057 / C3058) +
                              C3333 * C2966 * C3056 / C3058) -
                             C3334 * C2966 * C3056 * C3057 / xc_math::pow(C3058, 2);
        const double C3336 =
            (C2921 * xc_math::pow(rhoB, C2921 - 1) * (C2929 / 2. + 0.0042 * C2930 / C2938) +
             C2953 * 0.0042 * xc_math::pow(rhoB, C2921) / C2938) -
            C2960 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 / xc_math::pow(C2938, 2);
        const double C3337 = C2965 * xc_math::sqrt(Pi) * -2 *
                             xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) * 2 * C2944 / 0.4356;
        const double C3338 =
            C2966 * 0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                (xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * xc_math::pow(C2944, 2)) -
            C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * 2 * C2944 /
                xc_math::pow(C2944, 4);
        const double C3339 = (C3337 / (0.66 * xc_math::sqrt(Pi)) + C3338) +
                             C2965 * -1.98 * C2944 / xc_math::pow(C2944, 4);
        const double C3340 = (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) /
                                  xc_math::pow(C2944, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * C2968) -
                             C2966 * (0.66 / C2944 - C2947) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3341 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C2944, 2)) *
                                 C2965 +
                             C3340;
        const double C3342 =
            ((((C2964 * 0. * C3063 +
                (C2964 * 0. * C3063 + (C3060 * 0.1584e2 * C3063 + 0. * (C3065 + C2947))) * C3239) +
               C2964 * 0.1584e2 * C3063 * C3336) +
              C2964 * (0.1584e2 * C3060 + 0. * C3063) * C3339) +
             C2964 * 0. * C3063 * C3341) +
            C2964 * 0. * C3063 * C2968;
        const double C3343 =
            (((C3313 + C2965 * C3335) - C3342 * C2965 / xc_math::pow(6. * C2943, 2)) +
             C2964 * C2965 * C3066 * 72. * C2943 / xc_math::pow(6. * C2943, 4)) +
            (C3059 - C3066 / xc_math::pow(6. * C2943, 2)) * C3240;
        const double C3344 =
            (C2921 * (C2921 - 1) * xc_math::pow(rhoB, C2921 - 2) *
                 (C2929 / 2. + 0.0042 * C2930 / C2938) +
             C2953 * 0.0042 * C2921 * xc_math::pow(rhoB, C2921 - 1) / C2938) -
            C2960 * C2921 * xc_math::pow(rhoB, C2921 - 1) * 0.0042 * C2930 / xc_math::pow(C2938, 2);
        const double C3345 =
            2.64 * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)))) * C3344 +
            C2966 * C3068 * 2.64 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3346 = C2921 * xc_math::pow(rhoB, C2921 - 1) * 2.64 *
                                 (1 - xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)))) +
                             C2966 * xc_math::pow(rhoB, C2921) * 2.64 *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3347 =
            (((C3345 / (6. * C2943) +
               ((-C2953 * 0.0042 * C3070 * 6. * C2938) / xc_math::pow(6. * C2943 * C2938, 2) -
                6. * C3069 / xc_math::pow(6. * C2943, 2)) *
                   C2964) +
              C3228 * 0.0042 * C3070 / (6. * C2943 * C2938)) +
             C3346 * 0.0042 * C2953 / (6. * C2943 * C2938)) -
            C2960 * C2953 * 0.0042 * C3070 * 6. * C2943 / xc_math::pow(6. * C2943 * C2938, 2);
        const double C3348 = (C2921 * xc_math::pow(rhoB, C2921 - 1) * 0.0042 * C2930 * 2.64 *
                                  (1 - xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)))) +
                              0.0042 * xc_math::pow(rhoB, C2921) * 2.64 *
                                  (1 - xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)))) * C2953) +
                             C2966 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 * 2.64 *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3349 = (((C3347 - C3235 * C3072 / (6. * C2943 * xc_math::pow(C2938, 2))) -
                               C3348 * C2960 / (6. * C2943 * xc_math::pow(C2938, 2))) +
                              C2964 * C2960 * C3072 * 6. * xc_math::pow(C2938, 2) /
                                  xc_math::pow(6. * C2943 * xc_math::pow(C2938, 2), 2)) +
                             C2960 * C2960 * C3072 * 6. * C2943 * 2 * C2938 /
                                 xc_math::pow(6. * C2943 * xc_math::pow(C2938, 2), 2);
        const double C3350 =
            (C2921 * xc_math::pow(rhoB, C2921 - 1) * (C2929 / 2. + 0.0042 * C2930 / C2938) +
             C2953 * 0.0042 * xc_math::pow(rhoB, C2921) / C2938) -
            C2960 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 / xc_math::pow(C2938, 2);
        const double C3351 = 2.64 *
                             (-8. * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) +
                              8. * C2945 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. *
                                  C2945 / xc_math::pow(4. * xc_math::pow(C2945, 2), 2)) *
                             C2966;
        const double C3352 =
            (((C3241 * C3074 * C3075 + C3350 * C2966 * C3075) + C3351 * C2966 * C3074) /
                 (xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943) -
             C2966 * C2966 * C3074 * C3075 * 16. * C2945 * 4. * xc_math::pow(C2945, 2) * 6. *
                 C2943 /
                 xc_math::pow(xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943, 2)) -
            C2964 * C2966 * C3074 * C3075 * 6. * xc_math::pow(4. * xc_math::pow(C2945, 2), 2) /
                xc_math::pow(xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943, 2);
        const double C3353 =
            (C2921 * xc_math::pow(rhoB, C2921 - 1) * (C2929 / 2. + 0.0042 * C2930 / C2938) +
             C2953 * 0.0042 * xc_math::pow(rhoB, C2921) / C2938) -
            C2960 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 / xc_math::pow(C2938, 2);
        const double C3354 =
            (0. * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)))) +
             0.1584e2 * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)))) * C3353) +
            (C3077 * 0.1584e2 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2) +
             0. * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))))) *
                C2966;
        const double C3357 =
            (C3239 * (C3078 + 0. * (C3080 + C2947)) + C3354 * C2964) / xc_math::pow(6. * C2943, 2) -
            C2964 * C2964 * (C3078 + 0. * (C3080 + C2947)) * 72. * C2943 /
                xc_math::pow(6. * C2943, 4);
        const double C3358 =
            (C2921 * (C2921 - 1) * xc_math::pow(rhoB, C2921 - 2) *
                 (C2929 / 2. + 0.0042 * C2930 / C2938) +
             C2953 * 0.0042 * C2921 * xc_math::pow(rhoB, C2921 - 1) / C2938) -
            C2960 * C2921 * xc_math::pow(rhoB, C2921 - 1) * 0.0042 * C2930 / xc_math::pow(C2938, 2);
        const double C3359 =
            (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                 xc_math::pow(C2944, 2) -
             xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 * C2968) +
            (0.66 / C2944 - C2947) *
                (-8. * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) +
                 8. * C2945 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                     xc_math::pow(4. * xc_math::pow(C2945, 2), 2)) *
                C2966;
        const double C3360 =
            ((C3358 * -2.64 * C3083 + C3359 * -2.64 * C3082) /
                 (xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943) -
             C2966 * C3082 * -2.64 * C3083 * 16. * C2945 * 4. * xc_math::pow(C2945, 2) * 6. *
                 C2943 /
                 xc_math::pow(xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943, 2)) -
            C2964 * C3082 * -2.64 * C3083 * 6. * xc_math::pow(4. * xc_math::pow(C2945, 2), 2) /
                xc_math::pow(xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943, 2);
        const double C3361 =
            (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                 xc_math::pow(C2944, 2) -
             xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 * C2968) +
            (0.66 / C2944 - C2947) *
                (-8. * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) +
                 8. * C2945 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                     xc_math::pow(4. * xc_math::pow(C2945, 2), 2)) *
                C2966;
        const double C3362 =
            (16. * C2945 * 4. * xc_math::pow(C2945, 2) * 6. * C2943 * C2938 * C2966 +
             6. * xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * C2938 * C2964) +
            xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943 * C2960;
        const double C3363 =
            ((C2953 * 0.0042 * C2921 * xc_math::pow(rhoB, C2921 - 1) * -2.64 * C3085 +
              C3228 * 0.0042 * xc_math::pow(rhoB, C2921) * -2.64 * C3085) +
             C3361 * C2953 * -0.011088 * xc_math::pow(rhoB, C2921)) /
                C3086 -
            C3362 * C2953 * 0.0042 * xc_math::pow(rhoB, C2921) * -2.64 * C3085 /
                xc_math::pow(C3086, 2);
        const double C3364 =
            (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                 xc_math::pow(C2944, 2) -
             xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 * C2968) +
            (0.66 / C2944 - C2947) *
                (-8. * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) +
                 8. * C2945 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                     xc_math::pow(4. * xc_math::pow(C2945, 2), 2)) *
                C2966;
        const double C3365 =
            ((C2960 * C2921 * xc_math::pow(rhoB, C2921 - 1) * 0.0042 * C2930 * -2.64 * C3088 +
              xc_math::pow(rhoB, C2921) * 0.0042 * C2930 * -2.64 * C3088 * C3235) +
             C2960 * 0.0042 * xc_math::pow(rhoB, C2921) * -2.64 * C3088 * C2953) +
            C2960 * -2.64 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 * C3364;
        const double C3366 =
            (16. * C2945 * 4. * xc_math::pow(C2945, 2) * 6. * C2943 * xc_math::pow(C2938, 2) *
                 C2966 +
             6. * xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * xc_math::pow(C2938, 2) * C2964) +
            xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943 * 2 * C2938 * C2960;
        const double C3367 =
            (C2921 * xc_math::pow(rhoB, C2921 - 1) * (C2929 / 2. + 0.0042 * C2930 / C2938) +
             C2953 * 0.0042 * xc_math::pow(rhoB, C2921) / C2938) -
            C2960 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 / xc_math::pow(C2938, 2);
        const double C3368 = 1.7424 *
                             (-8. * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) +
                              8. * C2945 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. *
                                  C2945 / xc_math::pow(4. * xc_math::pow(C2945, 2), 2)) *
                             C2966;
        const double C3369 =
            (16. * C2945 * 4. * xc_math::pow(C2945, 2) * xc_math::pow(C2944, 2) * 6. * C2943 *
                 C2966 +
             xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 2 * C2944 * 6. * C2943 * C2965) +
            6. * xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * xc_math::pow(C2944, 2) * C2964;
        const double C3370 =
            ((((((C3360 + C3363) - C3365 / C3090) + C3366 * C3089 / xc_math::pow(C3090, 2)) +
               C3240 * C3091 * C3092 / C3093) +
              C3367 * C2965 * C3092 / C3093) +
             C3368 * C2965 * C3091 / C3093) -
            C3369 * C2965 * C3091 * C3092 / xc_math::pow(C3093, 2);
        const double C3371 =
            (C2921 * xc_math::pow(rhoB, C2921 - 1) * (C2929 / 2. + 0.0042 * C2930 / C2938) +
             C2953 * 0.0042 * xc_math::pow(rhoB, C2921) / C2938) -
            C2960 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 / xc_math::pow(C2938, 2);
        const double C3372 = 2.64 *
                             (-8. * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) +
                              8. * C2945 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. *
                                  C2945 / xc_math::pow(4. * xc_math::pow(C2945, 2), 2)) *
                             C2966;
        const double C3373 =
            (((C3243 * C3095 * C3096 + C3371 * C2968 * C3096) + C3372 * C2968 * C3095) /
                 (xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943) -
             C2966 * C2968 * C3095 * C3096 * 16. * C2945 * 4. * xc_math::pow(C2945, 2) * 6. *
                 C2943 /
                 xc_math::pow(xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943, 2)) -
            C2964 * C2968 * C3095 * C3096 * 6. * xc_math::pow(4. * xc_math::pow(C2945, 2), 2) /
                xc_math::pow(xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943, 2);
        const double C3374 =
            (C2921 * xc_math::pow(rhoB, C2921 - 1) * (C2929 / 2. + 0.0042 * C2930 / C2938) +
             C2953 * 0.0042 * xc_math::pow(rhoB, C2921) / C2938) -
            C2960 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 / xc_math::pow(C2938, 2);
        const double C3375 =
            (C2945 * (-8. * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) +
                      8. * C2945 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                          xc_math::pow(4. * xc_math::pow(C2945, 2), 2)) +
             xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945) *
            C2966;
        const double C3376 = (8. * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                  xc_math::pow(4. * xc_math::pow(C2945, 2), 2) -
                              8. * C3099 * 16. * C2945 * 4. * xc_math::pow(C2945, 2) /
                                  xc_math::pow(4. * xc_math::pow(C2945, 2), 4)) *
                                 C2966 +
                             8. * C3375 / xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3377 = (((C3098 * -2.64 * (0.66 / C2944 - C2947) * C3100 * C3241 +
                                C2966 * -2.64 * (0.66 / C2944 - C2947) * C3100 * C3374) +
                               C2965 * C2966 * C3098 * 1.7424 * C3100 / xc_math::pow(C2944, 2)) +
                              C2966 * C3098 * 2.64 * C3100 * C2968) +
                             C2966 * C3098 * -2.64 * (0.66 / C2944 - C2947) * C3376;
        const double C3378 =
            (16. * C2945 * 4. * xc_math::pow(C2945, 2) * 6. * C2943 * C3101 * C2966 +
             6. * xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * C3101 * C2964) +
            xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943 * C3377;
        const double C3379 =
            (C2921 * xc_math::pow(rhoB, C2921 - 1) * (C2929 / 2. + 0.0042 * C2930 / C2938) +
             C2953 * 0.0042 * xc_math::pow(rhoB, C2921) / C2938) -
            C2960 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 / xc_math::pow(C2938, 2);
        const double C3380 =
            (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                 xc_math::pow(C2944, 2) -
             xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 * C2968) +
            (0.66 / C2944 - C2947) *
                (-8. * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) +
                 8. * C2945 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                     xc_math::pow(4. * xc_math::pow(C2945, 2), 2)) *
                C2966;
        const double C3381 = 192. * xc_math::pow(C2945, 2) * 6. * C2943 * C2966 +
                             96. * C2945 * 4. * xc_math::pow(C2945, 2) * C2964;
        const double C3382 = (((C3378 - C3103 * -2.64 * C3104 * C3105 * C3241) -
                               C2966 * -2.64 * C3104 * C3105 * C3379) -
                              C2966 * -2.64 * C3103 * C3105 * C3380) -
                             C2966 * C3103 * -2.64 * C3104 * C3381;
        const double C3383 =
            (C3382 / xc_math::pow(xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943, 2) -
             C2966 * C3106 * 32. * C2945 * 4. * xc_math::pow(C2945, 2) * 6. * C2943 *
                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943 /
                 xc_math::pow(xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943, 4)) -
            C2964 * C3106 * 72. * C2943 * xc_math::pow(4. * xc_math::pow(C2945, 2), 4) /
                xc_math::pow(xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943, 4);
        const double C3384 =
            (C2921 * xc_math::pow(rhoB, C2921 - 1) * (C2929 / 2. + 0.0042 * C2930 / C2938) +
             C2953 * 0.0042 * xc_math::pow(rhoB, C2921) / C2938) -
            C2960 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 / xc_math::pow(C2938, 2);
        const double C3385 =
            (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                 xc_math::pow(C2944, 2) -
             xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 * C2968) +
            (0.66 / C2944 - C2947) *
                (-8. * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) +
                 8. * C2945 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                     xc_math::pow(4. * xc_math::pow(C2945, 2), 2)) *
                C2966;
        const double C3386 =
            ((0. * C3109 + C3384 * -0.1584e2 * C3109) + C3385 * (-0.1584e2 * C3108 + 0. * C3109)) /
                xc_math::pow(4. * xc_math::pow(C2945, 2), 2) +
            C2966 *
                (xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 0. * C3109 -
                 C3108 * -0.1584e2 * C3109 * 16. * C2945 * 4. * xc_math::pow(C2945, 2)) /
                xc_math::pow(4. * xc_math::pow(C2945, 2), 4);
        const double C3389 =
            (C3239 * (C3110 + 0. * (C3112 + C2947)) + C3386 * C2964) / xc_math::pow(6. * C2943, 2) -
            C2964 * C2964 * (C3110 + 0. * (C3112 + C2947)) * 72. * C2943 /
                xc_math::pow(6. * C2943, 4);
        const double C3390 = ((((((((C3343 + C2968 * C3349) + C2968 * C3352) - C2968 * C3357) +
                                  ((C3073 + C3076) - C3081) * C3243) +
                                 C2966 * C3370) +
                                C2966 * C3373) +
                               C2966 * C3383) -
                              C2966 * C3389) +
                             (((C3094 + C3097) + C3107) - C3113) * C3241;
        const double C3391 = (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) /
                                  xc_math::pow(C2944, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * C2968) -
                             C2966 * (0.66 / C2944 - C2947) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3392 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C2944, 2)) *
                                 C2965 +
                             C3391;
        const double C3393 =
            ((C2921 * xc_math::pow(rhoB, C2921 - 1) * 0.0042 * C2930 * 0.1584e2 * (C3116 + C2947) +
              0.0042 * xc_math::pow(rhoB, C2921) * 0.1584e2 * (C3116 + C2947) * C2953) +
             (0.1584e2 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 + 0. * (C3116 + C2947)) *
                 C3392) +
            (0.1584e2 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 + 0. * (C3116 + C2947)) * C2968;
        const double C3394 =
            ((C3235 * C3117 + C3393 * C2960) /
                 (xc_math::pow(6. * C2943, 2) * xc_math::pow(C2938, 2)) -
             C2964 * C2960 * C3117 * 72. * C2943 * xc_math::pow(C2938, 2) /
                 xc_math::pow(xc_math::pow(6. * C2943, 2) * xc_math::pow(C2938, 2), 2)) -
            C2960 * C2960 * C3117 * xc_math::pow(6. * C2943, 2) * 2 * C2938 /
                xc_math::pow(xc_math::pow(6. * C2943, 2) * xc_math::pow(C2938, 2), 2);
        const double C3395 = (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) /
                                  xc_math::pow(C2944, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * C2968) -
                             C2966 * (0.66 / C2944 - C2947) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3396 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C2944, 2)) *
                                 C2965 +
                             C3395;
        const double C3397 =
            ((C2953 * 0.0042 * C2921 * xc_math::pow(rhoB, C2921 - 1) * 0.1584e2 * (C3120 + C2947) +
              (C2953 * 0. * (C3120 + C2947) +
               0.0042 * xc_math::pow(rhoB, C2921) * 0.1584e2 * (C3120 + C2947)) *
                  C3228) +
             C2953 * 0.0042 * (0.1584e2 * xc_math::pow(rhoB, C2921) + 0. * (C3120 + C2947)) *
                 C3396) +
            C2953 * 0.0042 * (0.1584e2 * xc_math::pow(rhoB, C2921) + 0. * (C3120 + C2947)) * C2968;
        const double C3398 =
            (C2921 * (C2921 - 1) * xc_math::pow(rhoB, C2921 - 2) *
                 (C2929 / 2. + 0.0042 * C2930 / C2938) +
             C2953 * 0.0042 * C2921 * xc_math::pow(rhoB, C2921 - 1) / C2938) -
            C2960 * C2921 * xc_math::pow(rhoB, C2921 - 1) * 0.0042 * C2930 / xc_math::pow(C2938, 2);
        const double C3399 = (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) /
                                  xc_math::pow(C2944, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * C2968) -
                             C2966 * (0.66 / C2944 - C2947) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3400 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C2944, 2)) *
                                 C2965 +
                             C3399;
        const double C3401 = (((0. * (C3124 + C2947) + C3398 * 0.1584e2 * (C3124 + C2947)) +
                               C3400 * (0.1584e2 * C3122 + 0. * (C3124 + C2947))) +
                              C2968 * (0.1584e2 * C3122 + 0. * (C3124 + C2947))) /
                                 xc_math::pow(6. * C2943, 2) +
                             C2964 *
                                 (xc_math::pow(6. * C2943, 2) * 0. * (C3124 + C2947) -
                                  C3122 * 0.1584e2 * (C3124 + C2947) * 72. * C2943) /
                                 xc_math::pow(6. * C2943, 4);
        const double C3402 = (((C3394 - C3397 / (xc_math::pow(6. * C2943, 2) * C2938)) +
                               C2964 * C3121 * 72. * C2943 * C2938 /
                                   xc_math::pow(xc_math::pow(6. * C2943, 2) * C2938, 2)) +
                              C2960 * C3121 * xc_math::pow(6. * C2943, 2) /
                                  xc_math::pow(xc_math::pow(6. * C2943, 2) * C2938, 2)) -
                             C3401;
        const double C3403 =
            (C2921 * xc_math::pow(rhoB, C2921 - 1) * (C2929 / 2. + 0.0042 * C2930 / C2938) +
             C2953 * 0.0042 * xc_math::pow(rhoB, C2921) / C2938) -
            C2960 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 / xc_math::pow(C2938, 2);
        const double C3404 = C2965 * xc_math::sqrt(Pi) * -2 *
                             xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) * 2 * C2944 / 0.4356;
        const double C3405 =
            C2966 * 0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                (xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * xc_math::pow(C2944, 2)) -
            C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * 2 * C2944 /
                xc_math::pow(C2944, 4);
        const double C3406 = (C3404 / (0.66 * xc_math::sqrt(Pi)) + C3405) +
                             C2965 * -1.98 * C2944 / xc_math::pow(C2944, 4);
        const double C3407 =
            ((C3240 * 6. * C3127 * 2.64 * C3130 + C3403 * 6. * C2965 * 2.64 * C3130) +
             C3406 * 6. * C2965 * 2.64 * C3127) /
                xc_math::pow(6. * C2943, 2) -
            C2964 * 6. * C2965 * C3127 * 2.64 * C3130 * 72. * C2943 / xc_math::pow(6. * C2943, 4);
        const double C3408 =
            (C2921 * xc_math::pow(rhoB, C2921 - 1) * (C2929 / 2. + 0.0042 * C2930 / C2938) +
             C2953 * 0.0042 * xc_math::pow(rhoB, C2921) / C2938) -
            C2960 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 / xc_math::pow(C2938, 2);
        const double C3409 =
            2.64 * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)))) * C3408 +
            C2966 * C3132 * 2.64 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3410 = (((C3402 - C3407) - C3243 * 6. * C3133 / xc_math::pow(6. * C2943, 2)) -
                              C3409 * 6. * C2968 / xc_math::pow(6. * C2943, 2)) +
                             C2964 * 6. * C2968 * C3133 * 72. * C2943 / xc_math::pow(6. * C2943, 4);
        const double C3411 =
            (C2921 * xc_math::pow(rhoB, C2921 - 1) * (C2929 / 2. + 0.0042 * C2930 / C2938) +
             C2953 * 0.0042 * xc_math::pow(rhoB, C2921) / C2938) -
            C2960 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 / xc_math::pow(C2938, 2);
        const double C3412 =
            (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                 xc_math::pow(C2944, 2) -
             xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 * C2968) +
            (0.66 / C2944 - C2947) *
                (-8. * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) +
                 8. * C2945 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                     xc_math::pow(4. * xc_math::pow(C2945, 2), 2)) *
                C2966;
        const double C3413 =
            ((C3135 * -2.64 * C3136 * 6. * xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * C3241 +
              C2966 * -2.64 * C3136 * 6. * xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * C3411) +
             C2966 * -2.64 * C3135 * 6. * xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * C3412) +
            C2966 * C3135 * -2.64 * C3136 * 96. * C2945 * 4. * xc_math::pow(C2945, 2) * C2966;
        const double C3414 =
            (C3413 / xc_math::pow(xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943, 2) -
             C2966 * C3137 * 32. * C2945 * 4. * xc_math::pow(C2945, 2) * 6. * C2943 *
                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943 /
                 xc_math::pow(xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943, 4)) -
            C2964 * C3137 * 72. * C2943 * xc_math::pow(4. * xc_math::pow(C2945, 2), 4) /
                xc_math::pow(xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943, 4);
        const double C3415 = (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) /
                                  xc_math::pow(C2944, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * C2968) -
                             C2966 * (0.66 / C2944 - C2947) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3416 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C2944, 2)) *
                                 C2965 +
                             C3415;
        const double C3417 =
            (C2921 * xc_math::pow(rhoB, C2921 - 1) * (C2929 / 2. + 0.0042 * C2930 / C2938) +
             C2953 * 0.0042 * xc_math::pow(rhoB, C2921) / C2938) -
            C2960 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 / xc_math::pow(C2938, 2);
        const double C3418 = (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) /
                                  xc_math::pow(C2944, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * C2968) -
                             C2966 * (0.66 / C2944 - C2947) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3419 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C2944, 2)) *
                                 C2965 +
                             C3418;
        const double C3420 =
            ((((C2964 * 0. * (C3143 + C2947) * 72. * C2943 +
                (C2964 * 0. * (C3143 + C2947) + C3141 * 0.1584e2 * (C3143 + C2947)) * 72. * C2943 *
                    C3239) +
               C2964 * 0.1584e2 * (C3143 + C2947) * 72. * C2943 * C3417) +
              C2964 * (0.1584e2 * C3141 + 0. * (C3143 + C2947)) * 72. * C2943 * C3419) +
             C2964 * (0.1584e2 * C3141 + 0. * (C3143 + C2947)) * 72. * C2943 * C2968) +
            (72. * C2964 * C3141 * 0.1584e2 * (C3143 + C2947) +
             C2964 * 0. * (C3143 + C2947) * 72. * C2943) *
                C2964;
        const double C3421 = ((((xc_math::pow(6. * C2943, 2) * 0. * (C3140 + C2947) +
                                 (xc_math::pow(6. * C2943, 2) * 0. * (C3140 + C2947) +
                                  72. * C2943 * C2964 * 0. * (C3140 + C2947)) *
                                     C2964) +
                                xc_math::pow(6. * C2943, 2) * 0. * (C3140 + C2947) * C3239) +
                               xc_math::pow(6. * C2943, 2) * 0. * (C3140 + C2947) * C3416) +
                              xc_math::pow(6. * C2943, 2) * 0. * (C3140 + C2947) * C2968) +
                             (xc_math::pow(6. * C2943, 2) * 0. * (C3140 + C2947) - 1) * C3420;
        const double C3422 =
            (((C2964 * C3410 - C2964 * C3414) - C3421 * C2964 / xc_math::pow(6. * C2943, 4)) +
             C3145 * 24. * xc_math::pow(6. * C2943, 3) * xc_math::pow(C2964, 2) /
                 xc_math::pow(6. * C2943, 8)) +
            ((C3134 - C3138) - C3145 / xc_math::pow(6. * C2943, 4)) * C3239;
        const double C3423 = (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) /
                                  xc_math::pow(C2944, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * C2968) -
                             C2966 * (0.66 / C2944 - C2947) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3424 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C2944, 2)) *
                                 C2965 +
                             C3423;
        const double C3425 = (((1. - 2.64 * (C3148 + C2947) / (6. * C2943)) * 0.0042 * C2921 *
                                   xc_math::pow(rhoB, C2921 - 1) +
                               C3424 * -0.011088 * xc_math::pow(rhoB, C2921) / (6. * C2943)) +
                              C2968 * -0.011088 * xc_math::pow(rhoB, C2921) / (6. * C2943)) +
                             C2964 * 0.0042 * xc_math::pow(rhoB, C2921) * 0.1584e2 *
                                 (C3148 + C2947) / xc_math::pow(6. * C2943, 2);
        const double C3426 = (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) /
                                  xc_math::pow(C2944, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * C2968) -
                             C2966 * (0.66 / C2944 - C2947) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3427 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C2944, 2)) *
                                 C2965 +
                             C3426;
        const double C3428 =
            (((1. - 2.64 * (C3151 + C2947) / (6. * C2943)) * 0.0042 * C2921 * (C2921 - 1) *
                  xc_math::pow(rhoB, C2921 - 2) +
              C3427 * -0.011088 * C2921 * xc_math::pow(rhoB, C2921 - 1) / (6. * C2943)) +
             C2968 * -0.011088 * C2921 * xc_math::pow(rhoB, C2921 - 1) / (6. * C2943)) +
            C2964 * 0.0042 * C2921 * xc_math::pow(rhoB, C2921 - 1) * 0.1584e2 * (C3151 + C2947) /
                xc_math::pow(6. * C2943, 2);
        const double C3429 = C2965 * xc_math::sqrt(Pi) * -2 *
                             xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) * 2 * C2944 / 0.4356;
        const double C3430 =
            C2966 * 0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                (xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * xc_math::pow(C2944, 2)) -
            C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * 2 * C2944 /
                xc_math::pow(C2944, 4);
        const double C3431 = (C3429 / (0.66 * xc_math::sqrt(Pi)) + C3430) +
                             C2965 * -1.98 * C2944 / xc_math::pow(C2944, 4);
        const double C3432 =
            (((C2965 * 2.64 * C3155 * 0.0042 * C2921 * xc_math::pow(rhoB, C2921 - 1) +
               C3240 * 2.64 * C3155 * 0.0042 * xc_math::pow(rhoB, C2921)) +
              C3431 * C2965 * 0.011088 * xc_math::pow(rhoB, C2921)) /
                 (C2938 * 6. * C2943) -
             C2960 * C2965 * 2.64 * C3155 * 0.0042 * xc_math::pow(rhoB, C2921) * 6. * C2943 /
                 xc_math::pow(C2938 * 6. * C2943, 2)) -
            C2964 * C2965 * 2.64 * C3155 * 0.0042 * xc_math::pow(rhoB, C2921) * 6. * C2938 /
                xc_math::pow(C2938 * 6. * C2943, 2);
        const double C3433 = (((C3235 * C3149 + C3425 * C2960) / xc_math::pow(C2938, 2) +
                               ((-C2960 * C3149 * 2 * C2938) / xc_math::pow(C2938, 4) -
                                (-C3152) / xc_math::pow(C2938, 2)) *
                                   C2960) -
                              C3428 / C2938) +
                             C3432;
        const double C3434 = (1 - xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)))) * 0.0042 *
                                 C2921 * xc_math::pow(rhoB, C2921 - 1) +
                             C2966 * 0.0042 * xc_math::pow(rhoB, C2921) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3435 =
            (((C3433 + C3243 * 2.64 * C3158 / (C2938 * 6. * C2943)) +
              C3434 * 2.64 * C2968 / (C2938 * 6. * C2943)) -
             C2960 * C2968 * 2.64 * C3158 * 6. * C2943 / xc_math::pow(C2938 * 6. * C2943, 2)) -
            C2964 * C2968 * 2.64 * C3158 * 6. * C2938 / xc_math::pow(C2938 * 6. * C2943, 2);
        const double C3436 =
            (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                 xc_math::pow(C2944, 2) -
             xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 * C2968) +
            (0.66 / C2944 - C2947) *
                (-8. * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) +
                 8. * C2945 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                     xc_math::pow(4. * xc_math::pow(C2945, 2), 2)) *
                C2966;
        const double C3437 =
            (xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943 * C2960 +
             C2938 * 16. * C2945 * 4. * xc_math::pow(C2945, 2) * 6. * C2943 * C2966) +
            C2938 * 6. * xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * C2964;
        const double C3438 =
            ((C2966 * -2.64 * C3160 * 0.0042 * C2921 * xc_math::pow(rhoB, C2921 - 1) +
              C3241 * -2.64 * C3160 * 0.0042 * xc_math::pow(rhoB, C2921)) +
             C3436 * C2966 * -0.011088 * xc_math::pow(rhoB, C2921)) /
                C3161 -
            C3437 * C2966 * -2.64 * C3160 * 0.0042 * xc_math::pow(rhoB, C2921) /
                xc_math::pow(C3161, 2);
        const double C3439 = (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) /
                                  xc_math::pow(C2944, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * C2968) -
                             C2966 * (0.66 / C2944 - C2947) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3440 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C2944, 2)) *
                                 C2965 +
                             C3439;
        const double C3441 =
            (((C2964 * 0.1584e2 * (C3164 + C2947) * 0.0042 * C2921 * xc_math::pow(rhoB, C2921 - 1) +
               0. * (C3164 + C2947) * 0.0042 * xc_math::pow(rhoB, C2921)) +
              0.1584e2 * (C3164 + C2947) * 0.0042 * xc_math::pow(rhoB, C2921) * C3239) +
             (C2964 * 0.0066528e1 * xc_math::pow(rhoB, C2921) +
              0. * (C3164 + C2947) * 0.0042 * xc_math::pow(rhoB, C2921)) *
                 C3440) +
            (C2964 * 0.0066528e1 * xc_math::pow(rhoB, C2921) +
             0. * (C3164 + C2947) * 0.0042 * xc_math::pow(rhoB, C2921)) *
                C2968;
        const double C3442 = (((C3435 + C3438) - C3441 / (C2938 * xc_math::pow(6. * C2943, 2))) +
                              C2960 * C3165 * xc_math::pow(6. * C2943, 2) /
                                  xc_math::pow(C2938 * xc_math::pow(6. * C2943, 2), 2)) +
                             C2964 * C3165 * C2938 * 72. * C2943 /
                                 xc_math::pow(C2938 * xc_math::pow(6. * C2943, 2), 2);
        const double C3443 = (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) /
                                  xc_math::pow(C2944, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * C2968) -
                             C2966 * (0.66 / C2944 - C2947) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3444 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C2944, 2)) *
                                 C2965 +
                             C3443;
        const double C3445 =
            ((((1. - 2.64 * (C3168 + C2947) / (6. * C2943)) * C2921 *
                   xc_math::pow(rhoB, C2921 - 1) * 0.0042 * C2930 +
               C3444 * -2.64 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 / (6. * C2943)) +
              C2968 * -2.64 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 / (6. * C2943)) +
             C2964 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 * 0.1584e2 * (C3168 + C2947) /
                 xc_math::pow(6. * C2943, 2)) +
            (1. - 2.64 * (C3168 + C2947) / (6. * C2943)) * 0.0042 * xc_math::pow(rhoB, C2921) *
                C2953;
        const double C3446 = ((-C3445 * C2960 * 2 * C2938) / xc_math::pow(C2938, 4) -
                              C3235 * C3169 * 2 * C2938 / xc_math::pow(C2938, 4)) +
                             C2960 *
                                 (C2960 * C3169 * 2 * C2938 * 4 * xc_math::pow(C2938, 3) -
                                  xc_math::pow(C2938, 4) * 2 * C2960 * C3169) /
                                 xc_math::pow(C2938, 8);
        const double C3447 = (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) /
                                  xc_math::pow(C2944, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * C2968) -
                             C2966 * (0.66 / C2944 - C2947) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3448 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C2944, 2)) *
                                 C2965 +
                             C3447;
        const double C3449 = ((((1. - 2.64 * (C3172 + C2947) / (6. * C2943)) * C2921 * (C2921 - 1) *
                                    xc_math::pow(rhoB, C2921 - 2) * 0.0042 * C2930 +
                                C3448 * -2.64 * C2921 * xc_math::pow(rhoB, C2921 - 1) * 0.0042 *
                                    C2930 / (6. * C2943)) +
                               C2968 * -2.64 * C2921 * xc_math::pow(rhoB, C2921 - 1) * 0.0042 *
                                   C2930 / (6. * C2943)) +
                              C2964 * C2921 * xc_math::pow(rhoB, C2921 - 1) * 0.0042 * C2930 *
                                  0.1584e2 * (C3172 + C2947) / xc_math::pow(6. * C2943, 2)) +
                             (1. - 2.64 * (C3172 + C2947) / (6. * C2943)) * 0.0042 * C2921 *
                                 xc_math::pow(rhoB, C2921 - 1) * C2953;
        const double C3450 = (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) /
                                  xc_math::pow(C2944, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * C2968) -
                             C2966 * (0.66 / C2944 - C2947) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3451 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C2944, 2)) *
                                 C2965 +
                             C3450;
        const double C3452 = (((1. - 2.64 * (C3175 + C2947) / (6. * C2943)) * 0.0042 * C2921 *
                                   xc_math::pow(rhoB, C2921 - 1) +
                               C3451 * -0.011088 * xc_math::pow(rhoB, C2921) / (6. * C2943)) +
                              C2968 * -0.011088 * xc_math::pow(rhoB, C2921) / (6. * C2943)) +
                             C2964 * 0.0042 * xc_math::pow(rhoB, C2921) * 0.1584e2 *
                                 (C3175 + C2947) / xc_math::pow(6. * C2943, 2);
        const double C3453 = (((C3173 * 2 * C2938 / xc_math::pow(C2938, 4) -
                                (-C2953 * C3176 * 2 * C2938) / xc_math::pow(C2938, 4)) *
                                   C2960 -
                               C3449 / xc_math::pow(C2938, 2)) -
                              C3228 * C3176 / xc_math::pow(C2938, 2)) -
                             C3452 * C2953 / xc_math::pow(C2938, 2);
        const double C3454 = C2965 * xc_math::sqrt(Pi) * -2 *
                             xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) * 2 * C2944 / 0.4356;
        const double C3455 =
            C2966 * 0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                (xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * xc_math::pow(C2944, 2)) -
            C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * 2 * C2944 /
                xc_math::pow(C2944, 4);
        const double C3456 = (C3454 / (0.66 * xc_math::sqrt(Pi)) + C3455) +
                             C2965 * -1.98 * C2944 / xc_math::pow(C2944, 4);
        const double C3457 =
            ((C2965 * -2.64 * C3180 * C2921 * xc_math::pow(rhoB, C2921 - 1) * 0.0042 * C2930 -
              2.64 * C3180 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 * C3240) +
             C2965 * -2.64 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 * C3456) +
            C2965 * -2.64 * C3180 * 0.0042 * xc_math::pow(rhoB, C2921) * C2953;
        const double C3458 = (((C3446 - C3453) + C3457 / (xc_math::pow(C2938, 2) * 6. * C2943)) -
                              C2960 * C3181 * 2 * C2938 * 6. * C2943 /
                                  xc_math::pow(xc_math::pow(C2938, 2) * 6. * C2943, 2)) -
                             C2964 * C3181 * 6. * xc_math::pow(C2938, 2) /
                                 xc_math::pow(xc_math::pow(C2938, 2) * 6. * C2943, 2);
        const double C3459 = ((1 - xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)))) * C2921 *
                                  xc_math::pow(rhoB, C2921 - 1) * 0.0042 * C2930 +
                              C2966 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 *
                                  xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                  xc_math::pow(4. * xc_math::pow(C2945, 2), 2)) +
                             (1 - xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)))) * 0.0042 *
                                 xc_math::pow(rhoB, C2921) * C2953;
        const double C3460 = ((C3243 * -2.64 * C3183 + C3459 * -2.64 * C2968) /
                                  (xc_math::pow(C2938, 2) * 6. * C2943) -
                              C2960 * C2968 * -2.64 * C3183 * 2 * C2938 * 6. * C2943 /
                                  xc_math::pow(xc_math::pow(C2938, 2) * 6. * C2943, 2)) -
                             C2964 * C2968 * -2.64 * C3183 * 6. * xc_math::pow(C2938, 2) /
                                 xc_math::pow(xc_math::pow(C2938, 2) * 6. * C2943, 2);
        const double C3461 =
            (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                 xc_math::pow(C2944, 2) -
             xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 * C2968) +
            (0.66 / C2944 - C2947) *
                (-8. * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) +
                 8. * C2945 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                     xc_math::pow(4. * xc_math::pow(C2945, 2), 2)) *
                C2966;
        const double C3462 =
            ((C2966 * 2.64 * C3185 * C2921 * xc_math::pow(rhoB, C2921 - 1) * 0.0042 * C2930 +
              2.64 * C3185 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 * C3241) +
             C2966 * 2.64 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 * C3461) +
            C2966 * 2.64 * C3185 * 0.0042 * xc_math::pow(rhoB, C2921) * C2953;
        const double C3463 =
            (2 * C2938 * xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943 * C2960 +
             xc_math::pow(C2938, 2) * 16. * C2945 * 4. * xc_math::pow(C2945, 2) * 6. * C2943 *
                 C2966) +
            xc_math::pow(C2938, 2) * 6. * xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * C2964;
        const double C3464 = (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) /
                                  xc_math::pow(C2944, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * C2968) -
                             C2966 * (0.66 / C2944 - C2947) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3465 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C2944, 2)) *
                                 C2965 +
                             C3464;
        const double C3466 =
            ((-0.1584e2 * (C3189 + C2947) * C2921 * xc_math::pow(rhoB, C2921 - 1) * 0.0042 * C2930 -
              15.84 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 * C3465) -
             15.84 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 * C2968) -
            15.84 * (C3189 + C2947) * 0.0042 * xc_math::pow(rhoB, C2921) * C2953;
        const double C3467 =
            ((C3239 * C3190 + C3466 * C2964) /
                 (xc_math::pow(C2938, 2) * xc_math::pow(6. * C2943, 2)) -
             C2960 * C2964 * C3190 * 2 * C2938 * xc_math::pow(6. * C2943, 2) /
                 xc_math::pow(xc_math::pow(C2938, 2) * xc_math::pow(6. * C2943, 2), 2)) -
            C2964 * C2964 * C3190 * xc_math::pow(C2938, 2) * 72. * C2943 /
                xc_math::pow(xc_math::pow(C2938, 2) * xc_math::pow(6. * C2943, 2), 2);
        const double C3468 =
            ((((((((C3390 + C3422) + C2953 * C3442) + C3166 * C3228) + C2960 * C3458) +
                C2960 * C3460) +
               C3462 * C2960 / C3187) -
              C3463 * C2960 * C3186 / xc_math::pow(C3187, 2)) -
             C2960 * C3467) +
            (((C3182 + C3184) + C3186 / C3187) - C3191) * C3235;
        const double C3469 = (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) /
                                  xc_math::pow(C2944, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * C2968) -
                             C2966 * (0.66 / C2944 - C2947) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3470 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C2944, 2)) *
                                 C2965 +
                             C3469;
        const double C3471 = (((1. - 2.64 * (C3194 + C2947) / (6. * C2943)) * 0.0042 * C2921 *
                                   xc_math::pow(rhoB, C2921 - 1) +
                               C3470 * -0.011088 * xc_math::pow(rhoB, C2921) / (6. * C2943)) +
                              C2968 * -0.011088 * xc_math::pow(rhoB, C2921) / (6. * C2943)) +
                             C2964 * 0.0042 * xc_math::pow(rhoB, C2921) * 0.1584e2 *
                                 (C3194 + C2947) / xc_math::pow(6. * C2943, 2);
        const double C3472 = (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) /
                                  xc_math::pow(C2944, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * C2968) -
                             C2966 * (0.66 / C2944 - C2947) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3473 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C2944, 2)) *
                                 C2965 +
                             C3472;
        const double C3474 =
            (((((0. * (C3197 + C2947) / xc_math::pow(6. * C2943, 2) +
                 (1 / C2938 + 0. * (C3197 + C2947) / xc_math::pow(6. * C2943, 2)) * C3471) +
                (0. * (C3197 + C2947) / xc_math::pow(6. * C2943, 2) -
                 C3195 / xc_math::pow(C2938, 2)) *
                    C2960) +
               C3239 * 0. * (C3197 + C2947) / xc_math::pow(6. * C2943, 2)) +
              C3473 * 0. * (C3197 + C2947) / xc_math::pow(6. * C2943, 2)) +
             C2968 * 0. * (C3197 + C2947) / xc_math::pow(6. * C2943, 2)) +
            C2964 *
                (xc_math::pow(6. * C2943, 2) * 0. * (C3197 + C2947) -
                 C2964 * 0. * (C3197 + C2947) * 72. * C2943) /
                xc_math::pow(6. * C2943, 4);
        const double C3475 =
            (C2921 * xc_math::pow(rhoB, C2921 - 1) * (C2929 / 2. + 0.0042 * C2930 / C2938) +
             C2953 * 0.0042 * xc_math::pow(rhoB, C2921) / C2938) -
            C2960 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 / xc_math::pow(C2938, 2);
        const double C3476 = C2965 * xc_math::sqrt(Pi) * -2 *
                             xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) * 2 * C2944 / 0.4356;
        const double C3477 =
            C2966 * 0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                (xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * xc_math::pow(C2944, 2)) -
            C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * 2 * C2944 /
                xc_math::pow(C2944, 4);
        const double C3478 = (C3476 / (0.66 * xc_math::sqrt(Pi)) + C3477) +
                             C2965 * -1.98 * C2944 / xc_math::pow(C2944, 4);
        const double C3479 = (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) /
                                  xc_math::pow(C2944, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * C2968) -
                             C2966 * (0.66 / C2944 - C2947) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3480 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C2944, 2)) *
                                 C2965 +
                             C3479;
        const double C3481 =
            ((((((2.64 * C3202 / (6. * C2943) -
                  0. * (C3204 + C2947) / xc_math::pow(6. * C2943, 2)) *
                     C3475 -
                 0. * (C3204 + C2947) / xc_math::pow(6. * C2943, 2)) +
                (2.64 * C3199 / (6. * C2943) - 0. * (C3204 + C2947) / xc_math::pow(6. * C2943, 2)) *
                    C3478) +
               ((-6. * C3199 * 2.64 * C3202) / xc_math::pow(6. * C2943, 2) -
                (xc_math::pow(6. * C2943, 2) * 0. * (C3204 + C2947) -
                 C2964 * 0. * (C3204 + C2947) * 72. * C2943) /
                    xc_math::pow(6. * C2943, 4)) *
                   C2964) -
              C3239 * 0. * (C3204 + C2947) / xc_math::pow(6. * C2943, 2)) -
             C3480 * 0. * (C3204 + C2947) / xc_math::pow(6. * C2943, 2)) -
            C2968 * 0. * (C3204 + C2947) / xc_math::pow(6. * C2943, 2);
        const double C3482 =
            (C2921 * xc_math::pow(rhoB, C2921 - 1) * (C2929 / 2. + 0.0042 * C2930 / C2938) +
             C2953 * 0.0042 * xc_math::pow(rhoB, C2921) / C2938) -
            C2960 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 / xc_math::pow(C2938, 2);
        const double C3483 =
            2.64 * (1 - xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2)))) * C3482 +
            C2966 * C3206 * 2.64 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3484 = (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) /
                                  xc_math::pow(C2944, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * C2968) -
                             C2966 * (0.66 / C2944 - C2947) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3485 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C2944, 2)) *
                                 C2965 +
                             C3484;
        const double C3486 =
            (((((1 / (6. * C2943) - 0. * (C3209 + C2947) / xc_math::pow(6. * C2943, 2)) * C3483 -
                0. * (C3209 + C2947) / xc_math::pow(6. * C2943, 2)) +
               ((-6. * C3207) / xc_math::pow(6. * C2943, 2) -
                (xc_math::pow(6. * C2943, 2) * 0. * (C3209 + C2947) -
                 C2964 * 0. * (C3209 + C2947) * 72. * C2943) /
                    xc_math::pow(6. * C2943, 4)) *
                   C2964) -
              C3239 * 0. * (C3209 + C2947) / xc_math::pow(6. * C2943, 2)) -
             C3485 * 0. * (C3209 + C2947) / xc_math::pow(6. * C2943, 2)) -
            C2968 * 0. * (C3209 + C2947) / xc_math::pow(6. * C2943, 2);
        const double C3487 =
            (((((C3468 - C2990 * C3474) - C3198 * C3266) + C3002 * C3481) + C3205 * C3278) +
             C3005 * C3486) +
            C3210 * C3281;
        const double C3488 =
            (C2921 * xc_math::pow(rhoB, C2921 - 1) * (C2929 / 2. + 0.0042 * C2930 / C2938) +
             C2953 * 0.0042 * xc_math::pow(rhoB, C2921) / C2938) -
            C2960 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 / xc_math::pow(C2938, 2);
        const double C3489 =
            (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                 xc_math::pow(C2944, 2) -
             xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 * C2968) +
            (0.66 / C2944 - C2947) *
                (-8. * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) +
                 8. * C2945 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                     xc_math::pow(4. * xc_math::pow(C2945, 2), 2)) *
                C2966;
        const double C3490 =
            ((C3488 * -2.64 * C3213 + C3489 * -2.64 * C3212) /
                 (xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943) -
             C2966 * C3212 * -2.64 * C3213 * 16. * C2945 * 4. * xc_math::pow(C2945, 2) * 6. *
                 C2943 /
                 xc_math::pow(xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943, 2)) -
            C2964 * C3212 * -2.64 * C3213 * 6. * xc_math::pow(4. * xc_math::pow(C2945, 2), 2) /
                xc_math::pow(xc_math::pow(4. * xc_math::pow(C2945, 2), 2) * 6. * C2943, 2);
        const double C3491 = (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) /
                                  xc_math::pow(C2944, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * C2968) -
                             C2966 * (0.66 / C2944 - C2947) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3492 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C2944, 2)) *
                                 C2965 +
                             C3491;
        const double C3493 = (((((1 - 0. * (C3216 + C2947) / xc_math::pow(6. * C2943, 2)) * C3490 -
                                 0. * (C3216 + C2947) / xc_math::pow(6. * C2943, 2)) -
                                C3239 * 0. * (C3216 + C2947) / xc_math::pow(6. * C2943, 2)) -
                               C3492 * 0. * (C3216 + C2947) / xc_math::pow(6. * C2943, 2)) -
                              C2968 * 0. * (C3216 + C2947) / xc_math::pow(6. * C2943, 2)) -
                             C2964 *
                                 (xc_math::pow(6. * C2943, 2) * 0. * (C3216 + C2947) -
                                  C2964 * 0. * (C3216 + C2947) * 72. * C2943) /
                                 xc_math::pow(6. * C2943, 4);
        const double C3494 = (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) /
                                  xc_math::pow(C2944, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * C2968) -
                             C2966 * (0.66 / C2944 - C2947) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3495 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C2944, 2)) *
                                 C2965 +
                             C3494;
        const double C3496 =
            (C2921 * xc_math::pow(rhoB, C2921 - 1) * (C2929 / 2. + 0.0042 * C2930 / C2938) +
             C2953 * 0.0042 * xc_math::pow(rhoB, C2921) / C2938) -
            C2960 * xc_math::pow(rhoB, C2921) * 0.0042 * C2930 / xc_math::pow(C2938, 2);
        const double C3497 = (C2965 * -0.66 * xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) /
                                  xc_math::pow(C2944, 2) -
                              xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * C2968) -
                             C2966 * (0.66 / C2944 - C2947) *
                                 xc_math::exp(-1. / (4. * xc_math::pow(C2945, 2))) * -8. * C2945 /
                                 xc_math::pow(4. * xc_math::pow(C2945, 2), 2);
        const double C3498 = (xc_math::sqrt(Pi) * 2 * xc_math::exp(-xc_math::pow(C2944 / 0.66, 2)) /
                                  (0.66 * xc_math::sqrt(Pi)) -
                              -0.99 / xc_math::pow(C2944, 2)) *
                                 C2965 +
                             C3497;
        const double C3499 =
            (((((0. * (C3219 + C2947) + 0. * (C3222 + C2947)) +
                (0. * (C3219 + C2947) + 0. * (C3222 + C2947)) * C3239) +
               (0. * (C3219 + C2947) + 0. * (C3222 + C2947)) * C3495) +
              (0. * (C3219 + C2947) + (0.1584e2 * C3220 + 0. * (C3222 + C2947))) * C2968) +
             (0. * (C3219 + C2947) + 0.1584e2 * (C3222 + C2947)) * C3496) +
            (0. * (C3219 + C2947) + (0.1584e2 * C3220 + 0. * (C3222 + C2947))) * C3498;
        const double C3500 = ((((C3487 + C3003 * C3493) + C3217 * C3279) -
                               C3277 * C3223 / xc_math::pow(6. * C2943, 2)) -
                              C3499 * C3001 / xc_math::pow(6. * C2943, 2)) +
                             C2964 * C3001 * C3223 * 72. * C2943 / xc_math::pow(6. * C2943, 4);
        tensor.upper[3] = C3500;

        const double C3501 = 4. * Pi;
        const double C3502 = 9. * Pi;
        const double C3503 = rhoB + 1e-16;
        const double C3504 = -2. / 3.;
        const double C3505 = 1. / 3.;
        const double C3506 = 4. / 3.;
        const double C3507 = 5. / 3.;
        const double C3508 = 8. / 3.;
        const double C3509 = 9. / 3.;
        const double C3510 = 12. / 3.;
        const double C3511 = 24. / 3.;
        const double C3512 = xc_math::sqrt(sigmaBb);
        const double C3513 = 2 * C3512;
        const double C3514 = 3. / C3501;
        const double C3515 = xc_math::pow(C3503, C3504);
        const double C3516 = xc_math::pow(C3503, C3505);
        const double C3517 = xc_math::pow(C3503, C3506);
        const double C3518 = xc_math::pow(C3503, C3507);
        const double C3519 = xc_math::pow(C3503, C3508);
        const double C3520 = xc_math::pow(C3503, C3509);
        const double C3521 = xc_math::pow(C3503, C3510);
        const double C3522 = xc_math::pow(C3503, C3511);
        const double C3523 = xc_math::pow(rhoB, C3505);
        const double C3524 = xc_math::pow(rhoB, C3506);
        const double C3525 = 2. * C3519;
        const double C3526 = 3. * C3519;
        const double C3527 = 4. * C3515;
        const double C3528 = 4. * C3516;
        const double C3529 = 4. * C3523;
        const double C3530 = 16. * C3518;
        const double C3531 = 24. * C3518;
        const double C3532 = C3516 * sigmaBb;
        const double C3533 = sigmaBb * C3515;
        const double C3534 = C3512 / C3517;
        const double C3535 = xc_math::pow(C3514, C3505);
        const double C3536 = -8. * C3532;
        const double C3537 = -8. * C3533;
        const double C3538 = -0.0672 * C3532;
        const double C3539 = 3. * C3535;
        const double C3540 = C3512 * C3527;
        const double C3541 = C3512 * C3528;
        const double C3542 = C3517 * C3526;
        const double C3543 = C3517 * C3531;
        const double C3544 = C3519 * C3528;
        const double C3545 = excgrid::internal::AsinhOverX(C3534);
        const double C3546 = excgrid::internal::AsinhOverXDerivX2(C3534);
        const double C3547 = excgrid::internal::AsinhOverXDeriv2X2(C3534);
        const double C3548 = xc_math::pow(C3534, 2);
        const double C3549 = 0.0084 * C3548;
        const double C3550 = 3. * C3544;
        const double C3551 = C3521 * C3542;
        const double C3552 = C3545 * C3536;
        const double C3553 = C3545 * C3537;
        const double C3554 = C3546 * C3513;
        const double C3555 = C3547 * C3513;
        const double C3556 = C3548 * C3545;
        const double C3557 = C3548 + 1.;
        const double C3558 = xc_math::pow(C3542, 2);
        const double C3559 = 0.0252 * C3556;
        const double C3560 = 3. * C3551;
        const double C3561 = C3554 * C3540;
        const double C3562 = C3554 * C3541;
        const double C3563 = C3555 * C3541;
        const double C3564 = C3543 + C3550;
        const double C3565 = C3552 / C3542;
        const double C3566 = C3553 / 3.;
        const double C3567 = xc_math::sqrt(C3557);
        const double C3568 = 2 * C3567;
        const double C3569 = C3520 * C3562;
        const double C3570 = C3532 * C3562;
        const double C3571 = C3552 * C3564;
        const double C3572 = C3559 + 1.;
        const double C3573 = 1. / C3567;
        const double C3574 = C3561 / 3.;
        const double C3575 = C3562 / 3.;
        const double C3576 = C3563 / 3.;
        const double C3577 = 2. * C3572;
        const double C3578 = 8. * C3570;
        const double C3579 = 12. * C3569;
        const double C3580 = C3542 * C3568;
        const double C3581 = C3572 * C3538;
        const double C3582 = C3545 + C3573;
        const double C3583 = -C3575;
        const double C3584 = -C3576;
        const double C3585 = C3549 / C3572;
        const double C3586 = C3571 / 3.;
        const double C3587 = xc_math::pow(C3572, 2);
        const double C3588 = C3548 * C3582;
        const double C3589 = C3580 * C3557;
        const double C3590 = C3582 * C3536;
        const double C3591 = C3587 * C3525;
        const double C3592 = C3587 * C3530;
        const double C3593 = C3539 + C3585;
        const double C3594 = C3578 / C3560;
        const double C3595 = C3579 / 9.;
        const double C3596 = C3581 / C3542;
        const double C3597 = C3583 / C3521;
        const double C3598 = C3584 / C3521;
        const double C3599 = 0.0252 * C3588;
        const double C3600 = C3548 * C3597;
        const double C3601 = C3597 * C3536;
        const double C3602 = C3598 * C3513;
        const double C3603 = C3502 / C3593;
        const double C3604 = C3536 / C3589;
        const double C3605 = C3590 / C3542;
        const double C3606 = C3592 / 3.;
        const double C3607 = xc_math::pow(C3593, 2);
        const double C3608 = C3602 * C3541;
        const double C3609 = C3566 + C3601;
        const double C3610 = C3600 + C3565;
        const double C3611 = C3577 - C3599;
        const double C3612 = C3597 - C3604;
        const double C3613 = xc_math::sqrt(C3603);
        const double C3614 = 0.0252 * C3610;
        const double C3615 = 0.0504 * C3610;
        const double C3616 = 2 * C3613;
        const double C3617 = C3524 * C3611;
        const double C3618 = C3542 * C3609;
        const double C3619 = C3548 * C3612;
        const double C3620 = C3610 * C3572;
        const double C3621 = C3611 * C3529;
        const double C3622 = C3612 * C3536;
        const double C3623 = C3613 * C3515;
        const double C3624 = C3613 * C3516;
        const double C3625 = C3574 + C3608;
        const double C3626 = 0.0042 * C3617;
        const double C3627 = 2. * C3624;
        const double C3628 = C3521 * C3625;
        const double C3629 = C3548 * C3614;
        const double C3630 = C3607 * C3616;
        const double C3631 = C3620 * C3525;
        const double C3632 = C3620 * C3530;
        const double C3633 = C3619 + C3605;
        const double C3634 = C3618 - C3586;
        const double C3635 = C3621 / 3.;
        const double C3636 = C3623 / 3.;
        const double C3637 = 0.0084 * C3629;
        const double C3638 = 0.0252 * C3633;
        const double C3639 = 0.0504 * C3631;
        const double C3640 = C3587 * C3630;
        const double C3641 = 0.33 / C3627;
        const double C3642 = C3628 / 3.;
        const double C3643 = C3634 / C3558;
        const double C3644 = xc_math::pow(C3627, 2);
        const double C3645 = C3606 + C3639;
        const double C3646 = C3595 - C3642;
        const double C3647 = C3596 - C3637;
        const double C3648 = C3615 - C3638;
        const double C3649 = excgrid::internal::SrB88B0(C3641);
        const double C3650 = excgrid::internal::SrB88B1(C3641);
        const double C3651 = C3524 * C3648;
        const double C3652 = C3548 * C3646;
        const double C3653 = C3648 * C3529;
        const double C3654 = C3649 * C3626;
        const double C3655 = Pi * C3647;
        const double C3656 = 9. * C3655;
        const double C3657 = C3651 + C3635;
        const double C3658 = C3652 / C3522;
        const double C3659 = 0.0042 * C3657;
        const double C3660 = C3516 * C3656;
        const double C3661 = C3658 + C3594;
        const double C3662 = C3649 * C3659;
        const double C3663 = C3661 + C3643;
        const double C3664 = C3660 / C3640;
        const double C3665 = C3636 - C3664;
        const double C3666 = 0.66 * C3665;
        const double C3667 = C3650 * C3666;
        const double C3668 = -C3667;
        const double C3669 = C3668 / C3644;
        const double C3670 = C3669 * C3626;
        const double C3671 = C3662 + C3670;
        tensor.upper[22] =
            -(xc_math::pow(C3591, 2) *
                  ((C3591 *
                        ((C3649 * 0.0042 *
                              ((C3524 * (0.0504 * C3663 -
                                         0.0252 * ((C3548 * (C3646 / C3522 -
                                                             (C3589 * C3537 / 3. -
                                                              -8. * C3532 *
                                                                  (C3580 * C3536 / C3542 +
                                                                   (C3542 * -16. * C3532 / C3580 +
                                                                    2 * C3567 * C3564 / 3.) *
                                                                       C3557)) /
                                                                 xc_math::pow(C3589, 2)) +
                                                    C3622 / C3542) +
                                                   (C3542 * (C3582 * C3537 / 3. + C3622) -
                                                    C3590 * C3564 / 3.) /
                                                       C3558)) +
                                C3653 / 3.) +
                               (C3611 * 4. * xc_math::pow(rhoB, C3504) / 3. + C3653) / 3.) +
                          C3669 * C3659) +
                         (-0.0042 * C3657 * C3667 / C3644 +
                          0.0042 * C3617 *
                              (C3667 * 4. * C3665 * C3627 -
                               C3644 *
                                   (C3650 * 0.66 *
                                        ((C3613 * -2. * xc_math::pow(C3503, -5. / 3.) / 3. -
                                          C3515 * C3656 / C3640) /
                                             3. -
                                         (C3640 * (C3516 * 9. * Pi *
                                                       ((C3542 * (C3572 * -0.0672 * C3533 / 3. +
                                                                  0.0252 * C3610 * C3538) -
                                                         C3581 * C3564 / 3.) /
                                                            C3558 -
                                                        0.0084 * (C3548 * 0.0252 * C3663 +
                                                                  0.0252 * C3610 * C3536 / C3542)) +
                                                   9. * C3655 * C3515 / 3.) -
                                          C3660 * (C3587 * (C3607 * -18. * C3655 / C3640 +
                                                            2 * C3613 * C3593 * 2 * C3647 / C3587) +
                                                   0.0504 * C3620 * C3630)) /
                                             xc_math::pow(C3640, 2)) +
                                    (-excgrid::internal::SrB88B2(C3641) * C3666) / C3644 * C3666)) /
                              xc_math::pow(C3627, 4))) +
                    C3645 * C3671) -
                   (C3654 *
                        ((C3587 * 80. * xc_math::pow(C3503, 2. / 3.) / 3. + 0.0504 * C3632) / 3. +
                         0.0504 * (C3632 / 3. + (C3610 * C3614 + C3663 * C3572) * C3525)) +
                    C3671 * C3645)) -
              (C3591 * C3671 - C3654 * C3645) * 2 * C3645 * C3591) /
            xc_math::pow(C3591, 4);

        const double C3672 = 4. * Pi;
        const double C3673 = 9. * Pi;
        const double C3674 = rhoB + 1e-16;
        const double C3675 = sigmaBb + SigmaGuard;
        const double C3676 = -2. / 3.;
        const double C3677 = 1. / 3.;
        const double C3678 = 4. / 3.;
        const double C3679 = 5. / 3.;
        const double C3680 = 8. / 3.;
        const double C3681 = 12. / 3.;
        const double C3682 = 3. / C3672;
        const double C3683 = xc_math::sqrt(C3675);
        const double C3684 = xc_math::pow(C3674, C3676);
        const double C3685 = xc_math::pow(C3674, C3677);
        const double C3686 = xc_math::pow(C3674, C3678);
        const double C3687 = xc_math::pow(C3674, C3679);
        const double C3688 = xc_math::pow(C3674, C3680);
        const double C3689 = xc_math::pow(C3674, C3681);
        const double C3690 = xc_math::pow(rhoB, C3677);
        const double C3691 = xc_math::pow(rhoB, C3678);
        const double C3692 = -8. * C3685;
        const double C3693 = 0.0084 * C3683;
        const double C3694 = 2 * C3683;
        const double C3695 = 2. * C3688;
        const double C3696 = 3. * C3688;
        const double C3697 = 3. * C3689;
        const double C3698 = 4. * C3685;
        const double C3699 = 4. * C3690;
        const double C3700 = 16. * C3687;
        const double C3701 = C3683 * C3688;
        const double C3702 = C3685 * sigmaBb;
        const double C3703 = C3683 / C3686;
        const double C3704 = xc_math::pow(C3682, C3677);
        const double C3705 = -8. * C3702;
        const double C3706 = -0.0672 * C3702;
        const double C3707 = 2 * C3701;
        const double C3708 = 3. * C3704;
        const double C3709 = C3683 * C3698;
        const double C3710 = C3686 * C3696;
        const double C3711 = C3689 * C3701;
        const double C3712 = excgrid::internal::AsinhOverX(C3703);
        const double C3713 = excgrid::internal::AsinhOverXDerivX2(C3703);
        const double C3714 = excgrid::internal::AsinhOverXDeriv2X2(C3703);
        const double C3715 = xc_math::pow(C3703, 2);
        const double C3716 = 0.0084 * C3715;
        const double C3717 = C3712 * C3683;
        const double C3718 = C3712 * C3692;
        const double C3719 = C3712 * C3705;
        const double C3720 = C3713 * C3694;
        const double C3721 = C3714 * C3694;
        const double C3722 = C3715 * C3712;
        const double C3723 = C3715 + 1.;
        const double C3724 = C3713 / C3683;
        const double C3725 = 0.0252 * C3722;
        const double C3726 = C3720 * C3698;
        const double C3727 = C3720 * C3709;
        const double C3728 = C3717 / C3701;
        const double C3729 = C3719 / C3710;
        const double C3730 = C3720 / C3707;
        const double C3731 = C3721 / C3707;
        const double C3732 = xc_math::sqrt(C3723);
        const double C3733 = 2 * C3732;
        const double C3734 = C3683 * C3727;
        const double C3735 = C3715 * C3730;
        const double C3736 = C3730 * C3705;
        const double C3737 = C3731 * C3694;
        const double C3738 = C3725 + 1.;
        const double C3739 = 1. / C3732;
        const double C3740 = C3726 / C3694;
        const double C3741 = C3727 / 3.;
        const double C3742 = 2. * C3738;
        const double C3743 = C3701 * C3733;
        const double C3744 = C3710 * C3733;
        const double C3745 = C3738 * C3693;
        const double C3746 = C3738 * C3706;
        const double C3747 = C3712 + C3739;
        const double C3748 = C3718 + C3736;
        const double C3749 = C3724 + C3737;
        const double C3750 = C3735 + C3728;
        const double C3751 = -C3741;
        const double C3752 = C3716 / C3738;
        const double C3753 = C3734 / 3.;
        const double C3754 = xc_math::pow(C3738, 2);
        const double C3755 = 0.0252 * C3750;
        const double C3756 = 0.0504 * C3750;
        const double C3757 = C3715 * C3747;
        const double C3758 = C3743 * C3723;
        const double C3759 = C3744 * C3723;
        const double C3760 = C3747 * C3683;
        const double C3761 = C3747 * C3705;
        const double C3762 = C3749 * C3709;
        const double C3763 = C3750 * C3738;
        const double C3764 = C3754 * C3695;
        const double C3765 = C3754 * C3700;
        const double C3766 = C3708 + C3752;
        const double C3767 = -C3753;
        const double C3768 = C3745 / C3701;
        const double C3769 = C3746 / C3710;
        const double C3770 = C3748 / C3710;
        const double C3771 = C3751 / C3689;
        const double C3772 = 0.0252 * C3757;
        const double C3773 = C3715 * C3755;
        const double C3774 = C3715 * C3771;
        const double C3775 = C3763 * C3695;
        const double C3776 = C3740 + C3762;
        const double C3777 = C3673 / C3766;
        const double C3778 = C3683 / C3758;
        const double C3779 = C3705 / C3759;
        const double C3780 = C3760 / C3701;
        const double C3781 = C3761 / C3710;
        const double C3782 = C3765 / 3.;
        const double C3783 = C3767 / C3711;
        const double C3784 = xc_math::pow(C3766, 2);
        const double C3785 = 0.0084 * C3773;
        const double C3786 = C3715 * C3776;
        const double C3787 = C3774 + C3729;
        const double C3788 = C3730 - C3778;
        const double C3789 = C3742 - C3772;
        const double C3790 = C3771 - C3779;
        const double C3791 = xc_math::sqrt(C3777);
        const double C3792 = 0.0252 * C3787;
        const double C3793 = 0.0504 * C3787;
        const double C3794 = 2 * C3791;
        const double C3795 = C3691 * C3789;
        const double C3796 = C3715 * C3788;
        const double C3797 = C3715 * C3790;
        const double C3798 = C3787 * C3738;
        const double C3799 = C3789 * C3699;
        const double C3800 = C3791 * C3684;
        const double C3801 = C3791 * C3685;
        const double C3802 = C3768 - C3785;
        const double C3803 = C3786 / C3697;
        const double C3804 = 0.0042 * C3795;
        const double C3805 = 2. * C3801;
        const double C3806 = C3715 * C3792;
        const double C3807 = C3784 * C3794;
        const double C3808 = C3798 * C3695;
        const double C3809 = Pi * C3802;
        const double C3810 = C3796 + C3780;
        const double C3811 = C3797 + C3781;
        const double C3812 = C3783 - C3803;
        const double C3813 = C3799 / 3.;
        const double C3814 = C3800 / 3.;
        const double C3815 = 0.0084 * C3806;
        const double C3816 = 0.0252 * C3810;
        const double C3817 = 0.0252 * C3811;
        const double C3818 = 0.0504 * C3808;
        const double C3819 = 9. * C3809;
        const double C3820 = C3754 * C3807;
        const double C3821 = C3812 + C3770;
        const double C3822 = 0.33 / C3805;
        const double C3823 = xc_math::pow(C3805, 2);
        const double C3824 = C3685 * C3819;
        const double C3825 = C3782 + C3818;
        const double C3826 = C3756 - C3816;
        const double C3827 = C3769 - C3815;
        const double C3828 = C3793 - C3817;
        const double C3829 = excgrid::internal::SrB88B0(C3822);
        const double C3830 = excgrid::internal::SrB88B1(C3822);
        const double C3831 = -0.66 * C3824;
        const double C3832 = C3691 * C3826;
        const double C3833 = C3691 * C3828;
        const double C3834 = C3829 * C3804;
        const double C3835 = Pi * C3827;
        const double C3836 = 9. * C3835;
        const double C3837 = C3830 * C3831;
        const double C3838 = C3833 + C3813;
        const double C3839 = 0.0042 * C3838;
        const double C3840 = C3685 * C3836;
        const double C3841 = C3837 / C3820;
        const double C3842 = C3829 * C3839;
        const double C3843 = -C3841;
        const double C3844 = C3840 / C3820;
        const double C3845 = C3814 - C3844;
        const double C3846 = C3843 / C3823;
        const double C3847 = 0.66 * C3845;
        const double C3848 = C3830 * C3847;
        const double C3849 = -C3848;
        const double C3850 = C3849 / C3823;
        const double C3851 = C3850 * C3804;
        const double C3852 = C3842 + C3851;
        tensor.upper[31] =
            -(xc_math::pow(C3764, 2) *
                  ((C3764 *
                        ((C3829 * 0.0042 *
                              (C3691 * (0.0504 * C3821 -
                                        0.0252 * ((C3715 * ((-C3776 / 3.) / C3689 -
                                                            (C3759 * C3692 -
                                                             -8. * C3702 *
                                                                 (C3744 * C3683 / C3701 +
                                                                  C3723 * C3710 * C3694 / C3743)) /
                                                                xc_math::pow(C3759, 2)) +
                                                   C3790 * C3683 / C3701) +
                                                  (C3747 * C3692 + C3788 * C3705) / C3710)) +
                               C3826 * C3699 / 3.) +
                          C3846 * C3839) +
                         (-0.0042 * C3832 * C3848 / C3823 +
                          0.0042 * C3795 *
                              (C3848 * 2. * C3801 * -4. * C3824 / C3820 -
                               C3823 *
                                   (C3830 * 0.66 *
                                        ((-C3684 * C3819 / C3754) / (3. * C3807) -
                                         (C3820 * C3685 * 9. * Pi *
                                              ((C3738 * -0.0672 * C3685 + 0.0252 * C3750 * C3706) /
                                                   C3710 -
                                               0.0084 * (C3715 * 0.0252 * C3821 +
                                                         0.0252 * C3787 * C3683 / C3701)) -
                                          C3840 * (C3754 * (C3784 * -18. * C3809 / C3820 +
                                                            2 * C3791 * C3766 * 2 * C3802 / C3754) +
                                                   0.0504 * C3763 * C3807)) /
                                             xc_math::pow(C3820, 2)) +
                                    (-excgrid::internal::SrB88B2(C3822) * C3831 / C3820) / C3823 *
                                        C3847)) /
                              xc_math::pow(C3805, 4))) +
                    0.0504 * C3775 * C3852) -
                   (C3834 * (0.0504 * C3763 * C3700 / 3. +
                             0.0504 * (C3787 * C3755 + C3821 * C3738) * C3695) +
                    (C3829 * 0.0042 * C3832 + C3846 * C3804) * C3825)) -
              (C3764 * C3852 - C3834 * C3825) * 0.1008 * C3775 * C3764) /
            xc_math::pow(C3764, 4);

        const double C3853 = 4. * Pi;
        const double C3854 = 9. * Pi;
        const double C3855 = rhoB + 1e-16;
        const double C3856 = 1. / 3.;
        const double C3857 = 4. / 3.;
        const double C3858 = 8. / 3.;
        const double C3859 = 16. / 3.;
        const double C3860 = xc_math::sqrt(sigmaBb);
        const double C3861 = 3. / C3853;
        const double C3862 = xc_math::pow(C3855, C3856);
        const double C3863 = xc_math::pow(C3855, C3857);
        const double C3864 = xc_math::pow(C3855, C3858);
        const double C3865 = xc_math::pow(C3855, C3859);
        const double C3866 = xc_math::pow(rhoB, C3857);
        const double C3867 = 2. * C3864;
        const double C3868 = C3860 / C3863;
        const double C3869 = xc_math::pow(C3861, C3856);
        const double C3870 = 3. * C3869;
        const double C3871 = excgrid::internal::AsinhOverX(C3868);
        const double C3872 = excgrid::internal::AsinhOverXDerivX2(C3868);
        const double C3873 = excgrid::internal::AsinhOverXDeriv2X2(C3868);
        const double C3874 = xc_math::pow(C3868, 2);
        const double C3875 = 0.0084 * C3874;
        const double C3876 = C3874 * C3871;
        const double C3877 = C3874 + 1.;
        const double C3878 = C3871 / C3864;
        const double C3879 = C3872 / C3864;
        const double C3880 = C3872 / C3865;
        const double C3881 = C3873 / C3864;
        const double C3882 = 0.0252 * C3876;
        const double C3883 = C3874 * C3879;
        const double C3884 = C3874 * C3881;
        const double C3885 = C3879 / C3864;
        const double C3886 = xc_math::sqrt(C3877);
        const double C3887 = C3877 * C3886;
        const double C3888 = C3882 + 1.;
        const double C3889 = C3883 + C3878;
        const double C3890 = 1. / C3886;
        const double C3891 = C3884 / C3864;
        const double C3892 = 0.0084 * C3888;
        const double C3893 = 0.0252 * C3889;
        const double C3894 = 0.0504 * C3889;
        const double C3895 = 2. * C3888;
        const double C3896 = C3887 * 2;
        const double C3897 = C3889 * C3888;
        const double C3898 = C3871 + C3890;
        const double C3899 = C3891 + C3880;
        const double C3900 = C3875 / C3888;
        const double C3901 = xc_math::pow(C3888, 2);
        const double C3902 = C3874 * C3893;
        const double C3903 = C3874 * C3898;
        const double C3904 = C3896 * C3864;
        const double C3905 = C3897 * C3867;
        const double C3906 = C3901 * C3867;
        const double C3907 = C3870 + C3900;
        const double C3908 = C3899 + C3885;
        const double C3909 = C3892 / C3864;
        const double C3910 = C3898 / C3864;
        const double C3911 = 0.0084 * C3902;
        const double C3912 = 0.0252 * C3903;
        const double C3913 = 0.0504 * C3905;
        const double C3914 = 1 / C3904;
        const double C3915 = C3854 / C3907;
        const double C3916 = xc_math::pow(C3907, 2);
        const double C3917 = C3879 - C3914;
        const double C3918 = C3895 - C3912;
        const double C3919 = C3909 - C3911;
        const double C3920 = xc_math::sqrt(C3915);
        const double C3921 = 2 * C3920;
        const double C3922 = C3866 * C3918;
        const double C3923 = C3874 * C3917;
        const double C3924 = C3920 * C3862;
        const double C3925 = Pi * C3919;
        const double C3926 = C3917 / C3864;
        const double C3927 = 0.0042 * C3922;
        const double C3928 = 2. * C3924;
        const double C3929 = 9. * C3925;
        const double C3930 = C3916 * C3921;
        const double C3931 = C3923 + C3910;
        const double C3932 = 0.0252 * C3931;
        const double C3933 = C3862 * C3929;
        const double C3934 = C3901 * C3930;
        const double C3935 = 0.33 / C3928;
        const double C3936 = xc_math::pow(C3928, 2);
        const double C3937 = -0.66 * C3933;
        const double C3938 = C3894 - C3932;
        const double C3939 = excgrid::internal::SrB88B0(C3935);
        const double C3940 = excgrid::internal::SrB88B1(C3935);
        const double C3941 = xc_math::pow(C3934, 2);
        const double C3942 = C3866 * C3938;
        const double C3943 = C3939 * C3927;
        const double C3944 = C3940 * C3937;
        const double C3945 = 0.0042 * C3942;
        const double C3946 = C3944 / C3934;
        const double C3947 = C3939 * C3945;
        const double C3948 = -C3946;
        const double C3949 = C3948 / C3936;
        const double C3950 = C3949 * C3927;
        const double C3951 = C3947 + C3950;
        tensor.upper[34] =
            -(xc_math::pow(C3906, 2) *
                  ((C3906 *
                        ((C3939 * 0.0042 * C3866 *
                              (0.0504 * C3908 -
                               0.0252 *
                                   ((C3874 * (C3881 / C3864 -
                                              (-2 * (C3877 / (C3886 * 2 * C3864) + C3886 / C3864) *
                                               C3864) /
                                                  xc_math::pow(C3904, 2)) +
                                     C3926) +
                                    C3926)) +
                          C3949 * C3945) +
                         (-0.0042 * C3942 * C3944 / (C3934 * C3936) +
                          0.0042 * C3922 *
                              (2. * C3924 * -4. * C3933 * C3944 / C3941 -
                               C3936 *
                                   (C3934 * (C3940 * -0.66 * C3862 * 9. * Pi *
                                                 (0.00021168 * C3889 / C3864 -
                                                  0.0084 * (C3874 * 0.0252 * C3908 +
                                                            C3889 * 0.0252 / C3864)) +
                                             (-excgrid::internal::SrB88B2(C3935) * C3937 / C3934) /
                                                 C3936 * C3937) -
                                    C3944 * (C3901 * (C3919 * Pi * -18. / (C3920 * 2 * C3901) +
                                                      2 * C3920 * C3907 * 2 * C3919 / C3901) +
                                             0.0504 * C3897 * C3930)) /
                                   C3941) /
                              xc_math::pow(C3928, 4))) +
                    0.0504 * C3905 * C3951) -
                   (C3943 * 0.0504 * (C3889 * C3893 + C3908 * C3888) * C3867 + C3951 * C3913)) -
              (C3906 * C3951 - C3943 * C3913) * 0.1008 * C3905 * C3906) /
            xc_math::pow(C3906, 4);

    } else
    {
        const double C4777 = 4. * Pi;
        const double C4778 = 9. * Pi;
        const double C4779 = rhoB + 1e-16;
        const double C4780 = 1. / 3.;
        const double C4781 = 4. / 3.;
        const double C4782 = xc_math::sqrt(sigmaBb);
        const double C4783 = 0.0252 * C4782;
        const double C4784 = 3. / C4777;
        const double C4785 = xc_math::pow(C4779, C4780);
        const double C4786 = xc_math::pow(C4779, C4781);
        const double C4787 = C4782 / C4786;
        const double C4788 = xc_math::pow(C4784, C4780);
        const double C4789 = 3. * C4788;
        const double C4790 = xc_math::pow(C4787, 2);
        const double C4791 = 0.0084 * C4790;
        const double C4792 = C4790 + 1.;
        const double C4793 = xc_math::sqrt(C4792);
        const double C4794 = C4787 + C4793;
        const double C4795 = xc_math::log(C4794);
        const double C4796 = C4795 * C4783;
        const double C4797 = C4796 / C4786;
        const double C4798 = C4797 + 1.;
        const double C4799 = C4791 / C4798;
        const double C4800 = C4789 + C4799;
        const double C4801 = C4778 / C4800;
        const double C4802 = xc_math::sqrt(C4801);
        const double C4803 = C4802 * C4785;
        const double C4804 = 2. * C4803;
        const double C4805 = C4804 / 0.66;
        const double C4807 = 1;
        const double C4808 = C4780 * xc_math::pow(C4779, C4780 - 1) * C4807;
        const double C4809 = C4781 * xc_math::pow(C4779, C4781 - 1) * C4807;
        const double C4810 =
            (-C4809 * xc_math::sqrt(sigmaBb + SigmaGuard)) / xc_math::pow(C4786, 2);
        const double C4811 = 2 * C4787 * C4810;
        const double C4812 = 0.0084 * C4811;
        const double C4813 = C4811;
        const double C4814 = C4810 + C4813 / (2 * xc_math::sqrt(C4792));
        const double C4815 = C4814 / C4794;
        const double C4816 = C4783 * C4815;
        const double C4817 = C4816 / C4786 - C4809 * C4796 / xc_math::pow(C4786, 2);
        const double C4818 = C4817;
        const double C4819 = C4812 / C4798 - C4818 * C4791 / xc_math::pow(C4798, 2);
        const double C4820 = C4819;
        const double C4821 = (-C4820 * C4778) / xc_math::pow(C4800, 2);
        const double C4822 =
            C4821 * C4785 / (2 * xc_math::sqrt(C4801)) + xc_math::sqrt(C4801) * C4808;
        const double C4823 = 2. * C4822;
        const double C4824 = C4823 / 0.66;
        const double C4979 =
            C4780 * (C4780 - 1) * xc_math::pow(C4779, C4780 - 2) * xc_math::pow(C4807, 2);
        const double C4980 =
            C4781 * (C4781 - 1) * xc_math::pow(C4779, C4781 - 2) * xc_math::pow(C4807, 2);
        const double C4981 = C4809 * C4809 * xc_math::sqrt(sigmaBb + SigmaGuard) * 2 * C4786 /
                                 xc_math::pow(C4786, 4) -
                             C4980 * xc_math::sqrt(sigmaBb + SigmaGuard) / xc_math::pow(C4786, 2);
        const double C4982 = 2 * xc_math::pow(C4810, 2) + 2 * C4787 * C4981;
        const double C4983 = 0.0084 * C4982;
        const double C4984 = C4982;
        const double C4985 = (C4981 + C4984 / (2 * xc_math::sqrt(C4792))) -
                             xc_math::pow(C4813, 2) /
                                 (xc_math::sqrt(C4792) * xc_math::pow(2 * xc_math::sqrt(C4792), 2));
        const double C4986 = C4985 / C4794 - xc_math::pow(C4814, 2) / xc_math::pow(C4794, 2);
        const double C4987 = C4783 * C4986;
        const double C4988 =
            ((C4987 / C4786 + ((-C4816) / xc_math::pow(C4786, 2) -
                               (-C4809 * C4796 * 2 * C4786) / xc_math::pow(C4786, 4)) *
                                  C4809) -
             C4980 * C4796 / xc_math::pow(C4786, 2)) -
            C4816 * C4809 / xc_math::pow(C4786, 2);
        const double C4989 = C4988;
        const double C4990 =
            ((C4983 / C4798 + ((-C4812) / xc_math::pow(C4798, 2) -
                               (-C4818 * C4791 * 2 * C4798) / xc_math::pow(C4798, 4)) *
                                  C4818) -
             C4989 * C4791 / xc_math::pow(C4798, 2)) -
            C4812 * C4818 / xc_math::pow(C4798, 2);
        const double C4991 = C4990;
        const double C4992 = C4820 * C4820 * C4778 * 2 * C4800 / xc_math::pow(C4800, 4) -
                             C4991 * C4778 / xc_math::pow(C4800, 2);
        const double C4993 =
            ((C4992 * C4785 + C4808 * C4821) / (2 * xc_math::sqrt(C4801)) +
             (C4808 / (2 * xc_math::sqrt(C4801)) -
              C4821 * C4785 / (xc_math::sqrt(C4801) * xc_math::pow(2 * xc_math::sqrt(C4801), 2))) *
                 C4821) +
            xc_math::sqrt(C4801) * C4979;
        const double C4994 = 2. * C4993;
        const double C4995 = C4994 / 0.66;
        const double C4841 =
            C4780 * (C4780 - 1) * xc_math::pow(C4779, C4780 - 2) * xc_math::pow(C4807, 2);
        const double C4842 =
            C4781 * (C4781 - 1) * xc_math::pow(C4779, C4781 - 2) * xc_math::pow(C4807, 2);
        const double C4843 = C4809 * C4809 * xc_math::sqrt(sigmaBb + SigmaGuard) * 2 * C4786 /
                                 xc_math::pow(C4786, 4) -
                             C4842 * xc_math::sqrt(sigmaBb + SigmaGuard) / xc_math::pow(C4786, 2);
        const double C4844 = 2 * xc_math::pow(C4810, 2) + 2 * C4787 * C4843;
        const double C4845 = 0.0084 * C4844;
        const double C4846 = C4844;
        const double C4847 = (C4843 + C4846 / (2 * xc_math::sqrt(C4792))) -
                             xc_math::pow(C4813, 2) /
                                 (xc_math::sqrt(C4792) * xc_math::pow(2 * xc_math::sqrt(C4792), 2));
        const double C4848 = C4847 / C4794 - xc_math::pow(C4814, 2) / xc_math::pow(C4794, 2);
        const double C4849 = C4783 * C4848;
        const double C4850 =
            ((C4849 / C4786 + ((-C4816) / xc_math::pow(C4786, 2) -
                               (-C4809 * C4796 * 2 * C4786) / xc_math::pow(C4786, 4)) *
                                  C4809) -
             C4842 * C4796 / xc_math::pow(C4786, 2)) -
            C4816 * C4809 / xc_math::pow(C4786, 2);
        const double C4851 = C4850;
        const double C4852 =
            ((C4845 / C4798 + ((-C4812) / xc_math::pow(C4798, 2) -
                               (-C4818 * C4791 * 2 * C4798) / xc_math::pow(C4798, 4)) *
                                  C4818) -
             C4851 * C4791 / xc_math::pow(C4798, 2)) -
            C4812 * C4818 / xc_math::pow(C4798, 2);
        const double C4853 = C4852;
        const double C4854 = C4820 * C4820 * C4778 * 2 * C4800 / xc_math::pow(C4800, 4) -
                             C4853 * C4778 / xc_math::pow(C4800, 2);
        const double C4855 =
            ((C4854 * C4785 + C4808 * C4821) / (2 * xc_math::sqrt(C4801)) +
             (C4808 / (2 * xc_math::sqrt(C4801)) -
              C4821 * C4785 / (xc_math::sqrt(C4801) * xc_math::pow(2 * xc_math::sqrt(C4801), 2))) *
                 C4821) +
            xc_math::sqrt(C4801) * C4841;
        const double C4856 = 2. * C4855;
        const double C4857 = C4856 / 0.66;
        const double C4858 = (xc_math::pow(C4805, 2) / 9. - xc_math::pow(C4805, 4) / 60.) +
                             xc_math::pow(C4805, 6) / 420.;
        const double C4859 =
            (C4858 - xc_math::pow(C4805, 8) / 3240.) + xc_math::pow(C4805, 10) / 27720.;
        const double C4860 =
            (C4859 - xc_math::pow(C4805, 12) / 262080.) + xc_math::pow(C4805, 14) / 2721600.;
        const double C4861 =
            (C4860 - xc_math::pow(C4805, 16) / 30844800.) + xc_math::pow(C4805, 18) / 379209600.;
        const double C4862 = (C4861 - xc_math::pow(C4805, 20) / 5029516800.) +
                             xc_math::pow(C4805, 22) / 71610739200.;
        const double C4863 = (C4862 - xc_math::pow(C4805, 24) / 1089728640000.) * C4781 *
                             xc_math::pow(rhoB, C4781 - 1) * 0.0042 * C4790;
        const double C4864 = (xc_math::pow(C4805, 2) / 9. - xc_math::pow(C4805, 4) / 60.) +
                             xc_math::pow(C4805, 6) / 420.;
        const double C4865 =
            (C4864 - xc_math::pow(C4805, 8) / 3240.) + xc_math::pow(C4805, 10) / 27720.;
        const double C4866 =
            (C4865 - xc_math::pow(C4805, 12) / 262080.) + xc_math::pow(C4805, 14) / 2721600.;
        const double C4867 =
            (C4866 - xc_math::pow(C4805, 16) / 30844800.) + xc_math::pow(C4805, 18) / 379209600.;
        const double C4868 = (C4867 - xc_math::pow(C4805, 20) / 5029516800.) +
                             xc_math::pow(C4805, 22) / 71610739200.;
        const double C4869 = (C4868 - xc_math::pow(C4805, 24) / 1089728640000.) * 0.0042 * C4781 *
                             xc_math::pow(rhoB, C4781 - 1);
        const double C4870 = C4781 * (C4781 - 1) * xc_math::pow(rhoB, C4781 - 2) *
                             (C4789 / 2. + 0.0042 * C4790 / C4798);
        const double C4871 = (xc_math::pow(C4805, 2) / 9. - xc_math::pow(C4805, 4) / 60.) +
                             xc_math::pow(C4805, 6) / 420.;
        const double C4872 =
            (C4871 - xc_math::pow(C4805, 8) / 3240.) + xc_math::pow(C4805, 10) / 27720.;
        const double C4873 =
            (C4872 - xc_math::pow(C4805, 12) / 262080.) + xc_math::pow(C4805, 14) / 2721600.;
        const double C4874 =
            (C4873 - xc_math::pow(C4805, 16) / 30844800.) + xc_math::pow(C4805, 18) / 379209600.;
        const double C4875 = (C4874 - xc_math::pow(C4805, 20) / 5029516800.) +
                             xc_math::pow(C4805, 22) / 71610739200.;
        const double C4877 =
            C4781 * xc_math::pow(rhoB, C4781 - 1) * (C4789 / 2. + 0.0042 * C4790 / C4798);
        const double C4878 =
            (2 * C4805 / 9. - 4 * xc_math::pow(C4805, 3) / 60.) + 6 * xc_math::pow(C4805, 5) / 420.;
        const double C4879 =
            (C4878 - 8 * xc_math::pow(C4805, 7) / 3240.) + 10 * xc_math::pow(C4805, 9) / 27720.;
        const double C4880 = (C4879 - 12 * xc_math::pow(C4805, 11) / 262080.) +
                             14 * xc_math::pow(C4805, 13) / 2721600.;
        const double C4881 = (C4880 - 16 * xc_math::pow(C4805, 15) / 30844800.) +
                             18 * xc_math::pow(C4805, 17) / 379209600.;
        const double C4882 = (C4881 - 20 * xc_math::pow(C4805, 19) / 5029516800.) +
                             22 * xc_math::pow(C4805, 21) / 71610739200.;
        const double C4883 = C4877 * (C4882 - 24 * xc_math::pow(C4805, 23) / 1089728640000.);
        const double C4885 = (xc_math::pow(C4805, 2) / 9. - xc_math::pow(C4805, 4) / 60.) +
                             xc_math::pow(C4805, 6) / 420.;
        const double C4886 =
            (C4885 - xc_math::pow(C4805, 8) / 3240.) + xc_math::pow(C4805, 10) / 27720.;
        const double C4887 =
            (C4886 - xc_math::pow(C4805, 12) / 262080.) + xc_math::pow(C4805, 14) / 2721600.;
        const double C4888 =
            (C4887 - xc_math::pow(C4805, 16) / 30844800.) + xc_math::pow(C4805, 18) / 379209600.;
        const double C4889 = (C4888 - xc_math::pow(C4805, 20) / 5029516800.) +
                             xc_math::pow(C4805, 22) / 71610739200.;
        const double C4890 = (C4889 - xc_math::pow(C4805, 24) / 1089728640000.) *
                             xc_math::pow(rhoB, C4781) * 0.0042 * C4790;
        const double C4891 =
            (2 * C4805 / 9. - 4 * xc_math::pow(C4805, 3) / 60.) + 6 * xc_math::pow(C4805, 5) / 420.;
        const double C4892 =
            (C4891 - 8 * xc_math::pow(C4805, 7) / 3240.) + 10 * xc_math::pow(C4805, 9) / 27720.;
        const double C4893 = (C4892 - 12 * xc_math::pow(C4805, 11) / 262080.) +
                             14 * xc_math::pow(C4805, 13) / 2721600.;
        const double C4894 = (C4893 - 16 * xc_math::pow(C4805, 15) / 30844800.) +
                             18 * xc_math::pow(C4805, 17) / 379209600.;
        const double C4895 = (C4894 - 20 * xc_math::pow(C4805, 19) / 5029516800.) +
                             22 * xc_math::pow(C4805, 21) / 71610739200.;
        const double C4896 = (C4895 - 24 * xc_math::pow(C4805, 23) / 1089728640000.) *
                             xc_math::pow(rhoB, C4781) * 0.0042 * C4790;
        const double C4897 =
            (2 * C4805 / 9. - 4 * xc_math::pow(C4805, 3) / 60.) + 6 * xc_math::pow(C4805, 5) / 420.;
        const double C4898 =
            (C4897 - 8 * xc_math::pow(C4805, 7) / 3240.) + 10 * xc_math::pow(C4805, 9) / 27720.;
        const double C4899 = (C4898 - 12 * xc_math::pow(C4805, 11) / 262080.) +
                             14 * xc_math::pow(C4805, 13) / 2721600.;
        const double C4900 = (C4899 - 16 * xc_math::pow(C4805, 15) / 30844800.) +
                             18 * xc_math::pow(C4805, 17) / 379209600.;
        const double C4901 = (C4900 - 20 * xc_math::pow(C4805, 19) / 5029516800.) +
                             22 * xc_math::pow(C4805, 21) / 71610739200.;
        const double C4902 = (C4901 - 24 * xc_math::pow(C4805, 23) / 1089728640000.) * 0.0042 *
                             xc_math::pow(rhoB, C4781);
        const double C4903 =
            C4781 * xc_math::pow(rhoB, C4781 - 1) * (C4789 / 2. + 0.0042 * C4790 / C4798);
        const double C4904 =
            (2 * C4805 / 9. - 4 * xc_math::pow(C4805, 3) / 60.) + 6 * xc_math::pow(C4805, 5) / 420.;
        const double C4905 =
            (C4904 - 8 * xc_math::pow(C4805, 7) / 3240.) + 10 * xc_math::pow(C4805, 9) / 27720.;
        const double C4906 = (C4905 - 12 * xc_math::pow(C4805, 11) / 262080.) +
                             14 * xc_math::pow(C4805, 13) / 2721600.;
        const double C4907 = (C4906 - 16 * xc_math::pow(C4805, 15) / 30844800.) +
                             18 * xc_math::pow(C4805, 17) / 379209600.;
        const double C4908 = (C4907 - 20 * xc_math::pow(C4805, 19) / 5029516800.) +
                             22 * xc_math::pow(C4805, 21) / 71610739200.;
        const double C4909 = C4903 * (C4908 - 24 * xc_math::pow(C4805, 23) / 1089728640000.);
        const double C4910 =
            C4818 * C4896 / xc_math::pow(C4798, 2) - (C4811 * C4902 / C4798 + C4909);
        const double C4911 = xc_math::pow(rhoB, C4781) * (C4789 / 2. + 0.0042 * C4790 / C4798);
        const double C4912 =
            (2 / 9. - 12 * xc_math::pow(C4805, 2) / 60.) + 30 * xc_math::pow(C4805, 4) / 420.;
        const double C4913 =
            (C4912 - 56 * xc_math::pow(C4805, 6) / 3240.) + 90 * xc_math::pow(C4805, 8) / 27720.;
        const double C4914 = (C4913 - 132 * xc_math::pow(C4805, 10) / 262080.) +
                             182 * xc_math::pow(C4805, 12) / 2721600.;
        const double C4915 = (C4914 - 240 * xc_math::pow(C4805, 14) / 30844800.) +
                             306 * xc_math::pow(C4805, 16) / 379209600.;
        const double C4916 = (C4915 - 380 * xc_math::pow(C4805, 18) / 5029516800.) +
                             462 * xc_math::pow(C4805, 20) / 71610739200.;
        const double C4917 = C4911 * (C4916 - 552 * xc_math::pow(C4805, 22) / 1089728640000.);
        const double C4919 = (xc_math::pow(C4805, 2) / 9. - xc_math::pow(C4805, 4) / 60.) +
                             xc_math::pow(C4805, 6) / 420.;
        const double C4920 =
            (C4919 - xc_math::pow(C4805, 8) / 3240.) + xc_math::pow(C4805, 10) / 27720.;
        const double C4921 =
            (C4920 - xc_math::pow(C4805, 12) / 262080.) + xc_math::pow(C4805, 14) / 2721600.;
        const double C4922 =
            (C4921 - xc_math::pow(C4805, 16) / 30844800.) + xc_math::pow(C4805, 18) / 379209600.;
        const double C4923 = (C4922 - xc_math::pow(C4805, 20) / 5029516800.) +
                             xc_math::pow(C4805, 22) / 71610739200.;
        const double C4924 =
            (C4923 - xc_math::pow(C4805, 24) / 1089728640000.) * 0.0042 * xc_math::pow(rhoB, C4781);
        const double C4925 = (xc_math::pow(C4805, 2) / 9. - xc_math::pow(C4805, 4) / 60.) +
                             xc_math::pow(C4805, 6) / 420.;
        const double C4926 =
            (C4925 - xc_math::pow(C4805, 8) / 3240.) + xc_math::pow(C4805, 10) / 27720.;
        const double C4927 =
            (C4926 - xc_math::pow(C4805, 12) / 262080.) + xc_math::pow(C4805, 14) / 2721600.;
        const double C4928 =
            (C4927 - xc_math::pow(C4805, 16) / 30844800.) + xc_math::pow(C4805, 18) / 379209600.;
        const double C4929 = (C4928 - xc_math::pow(C4805, 20) / 5029516800.) +
                             xc_math::pow(C4805, 22) / 71610739200.;
        const double C4930 = (C4929 - xc_math::pow(C4805, 24) / 1089728640000.) * 0.0042 * C4781 *
                             xc_math::pow(rhoB, C4781 - 1);
        const double C4931 =
            (2 * C4805 / 9. - 4 * xc_math::pow(C4805, 3) / 60.) + 6 * xc_math::pow(C4805, 5) / 420.;
        const double C4932 =
            (C4931 - 8 * xc_math::pow(C4805, 7) / 3240.) + 10 * xc_math::pow(C4805, 9) / 27720.;
        const double C4933 = (C4932 - 12 * xc_math::pow(C4805, 11) / 262080.) +
                             14 * xc_math::pow(C4805, 13) / 2721600.;
        const double C4934 = (C4933 - 16 * xc_math::pow(C4805, 15) / 30844800.) +
                             18 * xc_math::pow(C4805, 17) / 379209600.;
        const double C4935 = (C4934 - 20 * xc_math::pow(C4805, 19) / 5029516800.) +
                             22 * xc_math::pow(C4805, 21) / 71610739200.;
        const double C4936 = (C4935 - 24 * xc_math::pow(C4805, 23) / 1089728640000.) * 0.0042 *
                             xc_math::pow(rhoB, C4781);
        const double C4937 =
            (C4818 * C4924 / xc_math::pow(C4798, 2) - C4930 / C4798) - C4824 * C4936 / C4798;
        const double C4938 = (xc_math::pow(C4805, 2) / 9. - xc_math::pow(C4805, 4) / 60.) +
                             xc_math::pow(C4805, 6) / 420.;
        const double C4939 =
            (C4938 - xc_math::pow(C4805, 8) / 3240.) + xc_math::pow(C4805, 10) / 27720.;
        const double C4940 =
            (C4939 - xc_math::pow(C4805, 12) / 262080.) + xc_math::pow(C4805, 14) / 2721600.;
        const double C4941 =
            (C4940 - xc_math::pow(C4805, 16) / 30844800.) + xc_math::pow(C4805, 18) / 379209600.;
        const double C4942 = (C4941 - xc_math::pow(C4805, 20) / 5029516800.) +
                             xc_math::pow(C4805, 22) / 71610739200.;
        const double C4943 = (C4942 - xc_math::pow(C4805, 24) / 1089728640000.) *
                             xc_math::pow(rhoB, C4781) * 0.0042 * C4790;
        const double C4944 = (-C4818 * C4943 * 2 * C4798) / xc_math::pow(C4798, 4);
        const double C4945 = (xc_math::pow(C4805, 2) / 9. - xc_math::pow(C4805, 4) / 60.) +
                             xc_math::pow(C4805, 6) / 420.;
        const double C4946 =
            (C4945 - xc_math::pow(C4805, 8) / 3240.) + xc_math::pow(C4805, 10) / 27720.;
        const double C4947 =
            (C4946 - xc_math::pow(C4805, 12) / 262080.) + xc_math::pow(C4805, 14) / 2721600.;
        const double C4948 =
            (C4947 - xc_math::pow(C4805, 16) / 30844800.) + xc_math::pow(C4805, 18) / 379209600.;
        const double C4949 = (C4948 - xc_math::pow(C4805, 20) / 5029516800.) +
                             xc_math::pow(C4805, 22) / 71610739200.;
        const double C4950 = (C4949 - xc_math::pow(C4805, 24) / 1089728640000.) * C4781 *
                             xc_math::pow(rhoB, C4781 - 1) * 0.0042 * C4790;
        const double C4951 = (xc_math::pow(C4805, 2) / 9. - xc_math::pow(C4805, 4) / 60.) +
                             xc_math::pow(C4805, 6) / 420.;
        const double C4952 =
            (C4951 - xc_math::pow(C4805, 8) / 3240.) + xc_math::pow(C4805, 10) / 27720.;
        const double C4953 =
            (C4952 - xc_math::pow(C4805, 12) / 262080.) + xc_math::pow(C4805, 14) / 2721600.;
        const double C4954 =
            (C4953 - xc_math::pow(C4805, 16) / 30844800.) + xc_math::pow(C4805, 18) / 379209600.;
        const double C4955 = (C4954 - xc_math::pow(C4805, 20) / 5029516800.) +
                             xc_math::pow(C4805, 22) / 71610739200.;
        const double C4956 =
            (C4955 - xc_math::pow(C4805, 24) / 1089728640000.) * 0.0042 * xc_math::pow(rhoB, C4781);
        const double C4957 =
            (-C4950) / xc_math::pow(C4798, 2) - C4811 * C4956 / xc_math::pow(C4798, 2);
        const double C4958 =
            (2 * C4805 / 9. - 4 * xc_math::pow(C4805, 3) / 60.) + 6 * xc_math::pow(C4805, 5) / 420.;
        const double C4959 =
            (C4958 - 8 * xc_math::pow(C4805, 7) / 3240.) + 10 * xc_math::pow(C4805, 9) / 27720.;
        const double C4960 = (C4959 - 12 * xc_math::pow(C4805, 11) / 262080.) +
                             14 * xc_math::pow(C4805, 13) / 2721600.;
        const double C4961 = (C4960 - 16 * xc_math::pow(C4805, 15) / 30844800.) +
                             18 * xc_math::pow(C4805, 17) / 379209600.;
        const double C4962 = (C4961 - 20 * xc_math::pow(C4805, 19) / 5029516800.) +
                             22 * xc_math::pow(C4805, 21) / 71610739200.;
        const double C4963 = (C4962 - 24 * xc_math::pow(C4805, 23) / 1089728640000.) *
                             xc_math::pow(rhoB, C4781) * 0.0042 * C4790;
        const double C4964 = (C4944 - C4957) - (-C4824 * C4963) / xc_math::pow(C4798, 2);
        const double C4965 = (xc_math::pow(C4805, 2) / 9. - xc_math::pow(C4805, 4) / 60.) +
                             xc_math::pow(C4805, 6) / 420.;
        const double C4966 =
            (C4965 - xc_math::pow(C4805, 8) / 3240.) + xc_math::pow(C4805, 10) / 27720.;
        const double C4967 =
            (C4966 - xc_math::pow(C4805, 12) / 262080.) + xc_math::pow(C4805, 14) / 2721600.;
        const double C4968 =
            (C4967 - xc_math::pow(C4805, 16) / 30844800.) + xc_math::pow(C4805, 18) / 379209600.;
        const double C4969 = (C4968 - xc_math::pow(C4805, 20) / 5029516800.) +
                             xc_math::pow(C4805, 22) / 71610739200.;
        const double C4970 =
            (C4969 - xc_math::pow(C4805, 24) / 1089728640000.) * 0.0042 * xc_math::pow(rhoB, C4781);
        const double C4972 = xc_math::pow(rhoB, C4781) * (C4789 / 2. + 0.0042 * C4790 / C4798);
        const double C4973 =
            (2 * C4805 / 9. - 4 * xc_math::pow(C4805, 3) / 60.) + 6 * xc_math::pow(C4805, 5) / 420.;
        const double C4974 =
            (C4973 - 8 * xc_math::pow(C4805, 7) / 3240.) + 10 * xc_math::pow(C4805, 9) / 27720.;
        const double C4975 = (C4974 - 12 * xc_math::pow(C4805, 11) / 262080.) +
                             14 * xc_math::pow(C4805, 13) / 2721600.;
        const double C4976 = (C4975 - 16 * xc_math::pow(C4805, 15) / 30844800.) +
                             18 * xc_math::pow(C4805, 17) / 379209600.;
        const double C4977 = (C4976 - 20 * xc_math::pow(C4805, 19) / 5029516800.) +
                             22 * xc_math::pow(C4805, 21) / 71610739200.;
        const double C4978 = C4972 * (C4977 - 24 * xc_math::pow(C4805, 23) / 1089728640000.);
        const double C5013 = C4780 * (C4780 - 1) * (C4780 - 2) * xc_math::pow(C4779, C4780 - 3) *
                             xc_math::pow(C4807, 2) * C4807;
        const double C5014 = C4781 * (C4781 - 1) * (C4781 - 2) * xc_math::pow(C4779, C4781 - 3) *
                             xc_math::pow(C4807, 2) * C4807;
        const double C5015 =
            (C4980 *
                 (C4809 * xc_math::sqrt(sigmaBb + SigmaGuard) * 2 * C4786 +
                  C4809 * xc_math::sqrt(sigmaBb + SigmaGuard) * 2 * C4786) /
                 xc_math::pow(C4786, 4) +
             ((xc_math::pow(C4786, 4) * C4809 * 2 * C4809 * xc_math::sqrt(sigmaBb + SigmaGuard) -
               C4809 * C4809 * xc_math::sqrt(sigmaBb + SigmaGuard) * 2 * C4786 * 4 *
                   xc_math::pow(C4786, 3)) /
                  xc_math::pow(C4786, 8) -
              (-C4842 * xc_math::sqrt(sigmaBb + SigmaGuard) * 2 * C4786) / xc_math::pow(C4786, 4)) *
                 C4809) -
            C5014 * xc_math::sqrt(sigmaBb + SigmaGuard) / xc_math::pow(C4786, 2);
        const double C5016 = (4 * C4810 * C4981 + 2 * C4843 * C4810) + 2 * C4787 * C5015;
        const double C5017 = 0.0084 * C5016;
        const double C5018 = C5016;
        const double C5019 =
            ((C5015 + C5018 / (2 * xc_math::sqrt(C4792))) +
             ((-C4846 / xc_math::sqrt(C4792)) / xc_math::pow(2 * xc_math::sqrt(C4792), 2) -
              (-xc_math::pow(C4813, 2) *
               (4 * C4792 / xc_math::sqrt(C4792) +
                xc_math::pow(2 * xc_math::sqrt(C4792), 2) / (2 * xc_math::sqrt(C4792)))) /
                  xc_math::pow(xc_math::sqrt(C4792) * xc_math::pow(2 * xc_math::sqrt(C4792), 2),
                               2)) *
                 C4813) -
            C4984 * 2 * C4813 / (xc_math::sqrt(C4792) * xc_math::pow(2 * xc_math::sqrt(C4792), 2));
        const double C5020 =
            (C5019 / C4794 + ((-C4847) / xc_math::pow(C4794, 2) -
                              (-xc_math::pow(C4814, 2) * 2 * C4794) / xc_math::pow(C4794, 4)) *
                                 C4814) -
            C4985 * 2 * C4814 / xc_math::pow(C4794, 2);
        const double C5021 = C4783 * C5020;
        const double C5022 =
            ((((C5021 / C4786 + ((((C4816 * 2 * C4786 / xc_math::pow(C4786, 4) -
                                    (C4809 * C4796 * 2 * C4786 * 4 * xc_math::pow(C4786, 3) -
                                     xc_math::pow(C4786, 4) * 2 * C4809 * C4796) /
                                        xc_math::pow(C4786, 8)) *
                                       C4809 -
                                   C4849 / xc_math::pow(C4786, 2)) -
                                  (-C4842 * C4796 * 2 * C4786) / xc_math::pow(C4786, 4)) -
                                 (-C4816 * C4809 * 2 * C4786) / xc_math::pow(C4786, 4)) *
                                    C4809) +
               ((-C4809) / xc_math::pow(C4786, 2) - C4809 / xc_math::pow(C4786, 2)) * C4987) +
              ((((-C4816) / xc_math::pow(C4786, 2) -
                 (-C4809 * C4796 * 2 * C4786) / xc_math::pow(C4786, 4)) +
                C4809 * C4796 * 2 * C4786 / xc_math::pow(C4786, 4)) -
               C4816 / xc_math::pow(C4786, 2)) *
                  C4980) +
             (2 * C4786 * xc_math::pow(C4809, 2) / xc_math::pow(C4786, 4) -
              C4842 / xc_math::pow(C4786, 2)) *
                 C4816) -
            C5014 * C4796 / xc_math::pow(C4786, 2);
        const double C5023 = C5022;
        const double C5024 =
            ((((C5017 / C4798 + ((((C4812 * 2 * C4798 / xc_math::pow(C4798, 4) -
                                    (C4818 * C4791 * 2 * C4798 * 4 * xc_math::pow(C4798, 3) -
                                     xc_math::pow(C4798, 4) * 2 * C4818 * C4791) /
                                        xc_math::pow(C4798, 8)) *
                                       C4818 -
                                   C4845 / xc_math::pow(C4798, 2)) -
                                  (-C4851 * C4791 * 2 * C4798) / xc_math::pow(C4798, 4)) -
                                 (-C4812 * C4818 * 2 * C4798) / xc_math::pow(C4798, 4)) *
                                    C4818) +
               ((-C4818) / xc_math::pow(C4798, 2) - C4818 / xc_math::pow(C4798, 2)) * C4983) +
              ((((-C4812) / xc_math::pow(C4798, 2) -
                 (-C4818 * C4791 * 2 * C4798) / xc_math::pow(C4798, 4)) +
                C4818 * C4791 * 2 * C4798 / xc_math::pow(C4798, 4)) -
               C4812 / xc_math::pow(C4798, 2)) *
                  C4989) +
             (2 * C4798 * xc_math::pow(C4818, 2) / xc_math::pow(C4798, 4) -
              C4851 / xc_math::pow(C4798, 2)) *
                 C4812) -
            C5023 * C4791 / xc_math::pow(C4798, 2);
        const double C5025 = C5024;
        const double C5026 = (C4991 * (C4820 * C4778 * 2 * C4800 + C4820 * C4778 * 2 * C4800) /
                                  xc_math::pow(C4800, 4) +
                              ((xc_math::pow(C4800, 4) * C4820 * 2 * C4820 * C4778 -
                                C4820 * C4820 * C4778 * 2 * C4800 * 4 * xc_math::pow(C4800, 3)) /
                                   xc_math::pow(C4800, 8) -
                               (-C4853 * C4778 * 2 * C4800) / xc_math::pow(C4800, 4)) *
                                  C4820) -
                             C5025 * C4778 / xc_math::pow(C4800, 2);
        const double C5027 =
            ((((C5026 * C4785 / (2 * xc_math::sqrt(C4801)) +
                (C4854 / (2 * xc_math::sqrt(C4801)) -
                 xc_math::pow(C4821, 2) /
                     (xc_math::sqrt(C4801) * xc_math::pow(2 * xc_math::sqrt(C4801), 2))) *
                    C4808) +
               C4979 * C4821 / xc_math::sqrt(C4801)) +
              (C4808 / (2 * xc_math::sqrt(C4801)) +
               ((C4808 / (2 * xc_math::sqrt(C4801)) -
                 C4821 * C4785 /
                     (xc_math::sqrt(C4801) * xc_math::pow(2 * xc_math::sqrt(C4801), 2))) -
                C4821 * C4785 /
                    (xc_math::sqrt(C4801) * xc_math::pow(2 * xc_math::sqrt(C4801), 2)))) *
                  C4992) +
             ((((-C4808 / xc_math::sqrt(C4801)) / xc_math::pow(2 * xc_math::sqrt(C4801), 2) -
                (-C4821 * C4785 *
                 (4 * C4801 / xc_math::sqrt(C4801) +
                  xc_math::pow(2 * xc_math::sqrt(C4801), 2) / (2 * xc_math::sqrt(C4801)))) /
                    xc_math::pow(xc_math::sqrt(C4801) * xc_math::pow(2 * xc_math::sqrt(C4801), 2),
                                 2)) *
                   C4821 -
               (C4854 * C4785 + C4808 * C4821) /
                   (xc_math::sqrt(C4801) * xc_math::pow(2 * xc_math::sqrt(C4801), 2))) +
              C4841 / (2 * xc_math::sqrt(C4801))) *
                 C4821) +
            xc_math::sqrt(C4801) * C5013;
        const double C5028 = 2. * C5027;
        const double C5029 = C5028 / 0.66;
        const double C5030 = ((2 * C4805 / 9. - 4 * xc_math::pow(C4805, 3) / 60.) +
                              6 * xc_math::pow(C4805, 5) / 420.) *
                             C4824;
        const double C5031 =
            C5030 +
            (10 * xc_math::pow(C4805, 9) / 27720. - 8 * xc_math::pow(C4805, 7) / 3240.) * C4824;
        const double C5032 = C5031 + (14 * xc_math::pow(C4805, 13) / 2721600. -
                                      12 * xc_math::pow(C4805, 11) / 262080.) *
                                         C4824;
        const double C5033 = C5032 + (18 * xc_math::pow(C4805, 17) / 379209600. -
                                      16 * xc_math::pow(C4805, 15) / 30844800.) *
                                         C4824;
        const double C5034 = C5033 + (22 * xc_math::pow(C4805, 21) / 71610739200. -
                                      20 * xc_math::pow(C4805, 19) / 5029516800.) *
                                         C4824;
        const double C5035 = (((C4862 - xc_math::pow(C4805, 24) / 1089728640000.) * C4781 *
                                   (C4781 - 1) * xc_math::pow(rhoB, C4781 - 2) * 0.0042 * C4790 +
                               C4781 * xc_math::pow(rhoB, C4781 - 1) * 0.0042 * C4790 * C5034) -
                              C4824 * C4781 * xc_math::pow(rhoB, C4781 - 1) * 0.0042 * C4790 * 24 *
                                  xc_math::pow(C4805, 23) / 1089728640000.) +
                             (C4862 - xc_math::pow(C4805, 24) / 1089728640000.) * 0.0042 * C4781 *
                                 xc_math::pow(rhoB, C4781 - 1) * C4811;
        const double C5036 = ((2 * C4805 / 9. - 4 * xc_math::pow(C4805, 3) / 60.) +
                              6 * xc_math::pow(C4805, 5) / 420.) *
                             C4824;
        const double C5037 =
            C5036 +
            (10 * xc_math::pow(C4805, 9) / 27720. - 8 * xc_math::pow(C4805, 7) / 3240.) * C4824;
        const double C5038 = C5037 + (14 * xc_math::pow(C4805, 13) / 2721600. -
                                      12 * xc_math::pow(C4805, 11) / 262080.) *
                                         C4824;
        const double C5039 = C5038 + (18 * xc_math::pow(C4805, 17) / 379209600. -
                                      16 * xc_math::pow(C4805, 15) / 30844800.) *
                                         C4824;
        const double C5040 = C5039 + (22 * xc_math::pow(C4805, 21) / 71610739200. -
                                      20 * xc_math::pow(C4805, 19) / 5029516800.) *
                                         C4824;
        const double C5041 = ((C4868 - xc_math::pow(C4805, 24) / 1089728640000.) * 0.0042 * C4781 *
                                  (C4781 - 1) * xc_math::pow(rhoB, C4781 - 2) +
                              0.0042 * C4781 * xc_math::pow(rhoB, C4781 - 1) * C5040) -
                             C4824 * 0.0042 * C4781 * xc_math::pow(rhoB, C4781 - 1) * 24 *
                                 xc_math::pow(C4805, 23) / 1089728640000.;
        const double C5042 =
            (C4781 * (C4781 - 1) * (C4781 - 2) * xc_math::pow(rhoB, C4781 - 3) *
                 (C4789 / 2. + 0.0042 * C4790 / C4798) +
             C4811 * 0.0042 * C4781 * (C4781 - 1) * xc_math::pow(rhoB, C4781 - 2) / C4798) -
            C4818 * C4781 * (C4781 - 1) * xc_math::pow(rhoB, C4781 - 2) * 0.0042 * C4790 /
                xc_math::pow(C4798, 2);
        const double C5043 = ((2 * C4805 / 9. - 4 * xc_math::pow(C4805, 3) / 60.) +
                              6 * xc_math::pow(C4805, 5) / 420.) *
                             C4824;
        const double C5044 =
            C5043 +
            (10 * xc_math::pow(C4805, 9) / 27720. - 8 * xc_math::pow(C4805, 7) / 3240.) * C4824;
        const double C5045 = C5044 + (14 * xc_math::pow(C4805, 13) / 2721600. -
                                      12 * xc_math::pow(C4805, 11) / 262080.) *
                                         C4824;
        const double C5046 = C5045 + (18 * xc_math::pow(C4805, 17) / 379209600. -
                                      16 * xc_math::pow(C4805, 15) / 30844800.) *
                                         C4824;
        const double C5047 = C5046 + (22 * xc_math::pow(C4805, 21) / 71610739200. -
                                      20 * xc_math::pow(C4805, 19) / 5029516800.) *
                                         C4824;
        const double C5048 = ((((C4982 * C4869 + C5041 * C4811) / C4798 -
                                C4818 * C4811 * C4869 / xc_math::pow(C4798, 2)) +
                               (C4875 - xc_math::pow(C4805, 24) / 1089728640000.) * C5042) +
                              C4870 * C5047) -
                             C4824 * C4870 * 24 * xc_math::pow(C4805, 23) / 1089728640000.;
        const double C5049 =
            (C4781 * (C4781 - 1) * xc_math::pow(rhoB, C4781 - 2) *
                 (C4789 / 2. + 0.0042 * C4790 / C4798) +
             C4811 * 0.0042 * C4781 * xc_math::pow(rhoB, C4781 - 1) / C4798) -
            C4818 * C4781 * xc_math::pow(rhoB, C4781 - 1) * 0.0042 * C4790 / xc_math::pow(C4798, 2);
        const double C5050 =
            ((2 / 9. - 12 * xc_math::pow(C4805, 2) / 60.) + 30 * xc_math::pow(C4805, 4) / 420.) *
            C4824;
        const double C5051 =
            C5050 +
            (90 * xc_math::pow(C4805, 8) / 27720. - 56 * xc_math::pow(C4805, 6) / 3240.) * C4824;
        const double C5052 = C5051 + (182 * xc_math::pow(C4805, 12) / 2721600. -
                                      132 * xc_math::pow(C4805, 10) / 262080.) *
                                         C4824;
        const double C5053 = C5052 + (306 * xc_math::pow(C4805, 16) / 379209600. -
                                      240 * xc_math::pow(C4805, 14) / 30844800.) *
                                         C4824;
        const double C5054 = C5053 + (462 * xc_math::pow(C4805, 20) / 71610739200. -
                                      380 * xc_math::pow(C4805, 18) / 5029516800.) *
                                         C4824;
        const double C5055 =
            ((C4882 - 24 * xc_math::pow(C4805, 23) / 1089728640000.) * C5049 + C4877 * C5054) -
            C4824 * C4877 * 552 * xc_math::pow(C4805, 22) / 1089728640000.;
        const double C5056 = ((((C4989 * C4863 + C5035 * C4818) / xc_math::pow(C4798, 2) -
                                C4818 * C4818 * C4863 * 2 * C4798 / xc_math::pow(C4798, 4)) -
                               C5048) -
                              C4824 * C5055) -
                             C4883 * C4995;
        const double C5057 = ((2 * C4805 / 9. - 4 * xc_math::pow(C4805, 3) / 60.) +
                              6 * xc_math::pow(C4805, 5) / 420.) *
                             C4824;
        const double C5058 =
            C5057 +
            (10 * xc_math::pow(C4805, 9) / 27720. - 8 * xc_math::pow(C4805, 7) / 3240.) * C4824;
        const double C5059 = C5058 + (14 * xc_math::pow(C4805, 13) / 2721600. -
                                      12 * xc_math::pow(C4805, 11) / 262080.) *
                                         C4824;
        const double C5060 = C5059 + (18 * xc_math::pow(C4805, 17) / 379209600. -
                                      16 * xc_math::pow(C4805, 15) / 30844800.) *
                                         C4824;
        const double C5061 = C5060 + (22 * xc_math::pow(C4805, 21) / 71610739200. -
                                      20 * xc_math::pow(C4805, 19) / 5029516800.) *
                                         C4824;
        const double C5062 = (((C4889 - xc_math::pow(C4805, 24) / 1089728640000.) * C4781 *
                                   xc_math::pow(rhoB, C4781 - 1) * 0.0042 * C4790 +
                               xc_math::pow(rhoB, C4781) * 0.0042 * C4790 * C5061) -
                              C4824 * xc_math::pow(rhoB, C4781) * 0.0042 * C4790 * 24 *
                                  xc_math::pow(C4805, 23) / 1089728640000.) +
                             (C4889 - xc_math::pow(C4805, 24) / 1089728640000.) * 0.0042 *
                                 xc_math::pow(rhoB, C4781) * C4811;
        const double C5063 =
            ((2 / 9. - 12 * xc_math::pow(C4805, 2) / 60.) + 30 * xc_math::pow(C4805, 4) / 420.) *
            C4824;
        const double C5064 =
            C5063 +
            (90 * xc_math::pow(C4805, 8) / 27720. - 56 * xc_math::pow(C4805, 6) / 3240.) * C4824;
        const double C5065 = C5064 + (182 * xc_math::pow(C4805, 12) / 2721600. -
                                      132 * xc_math::pow(C4805, 10) / 262080.) *
                                         C4824;
        const double C5066 = C5065 + (306 * xc_math::pow(C4805, 16) / 379209600. -
                                      240 * xc_math::pow(C4805, 14) / 30844800.) *
                                         C4824;
        const double C5067 = C5066 + (462 * xc_math::pow(C4805, 20) / 71610739200. -
                                      380 * xc_math::pow(C4805, 18) / 5029516800.) *
                                         C4824;
        const double C5068 = (((C4895 - 24 * xc_math::pow(C4805, 23) / 1089728640000.) * C4781 *
                                   xc_math::pow(rhoB, C4781 - 1) * 0.0042 * C4790 +
                               xc_math::pow(rhoB, C4781) * 0.0042 * C4790 * C5067) -
                              C4824 * xc_math::pow(rhoB, C4781) * 0.0042 * C4790 * 552 *
                                  xc_math::pow(C4805, 22) / 1089728640000.) +
                             (C4895 - 24 * xc_math::pow(C4805, 23) / 1089728640000.) * 0.0042 *
                                 xc_math::pow(rhoB, C4781) * C4811;
        const double C5069 =
            ((2 / 9. - 12 * xc_math::pow(C4805, 2) / 60.) + 30 * xc_math::pow(C4805, 4) / 420.) *
            C4824;
        const double C5070 =
            C5069 +
            (90 * xc_math::pow(C4805, 8) / 27720. - 56 * xc_math::pow(C4805, 6) / 3240.) * C4824;
        const double C5071 = C5070 + (182 * xc_math::pow(C4805, 12) / 2721600. -
                                      132 * xc_math::pow(C4805, 10) / 262080.) *
                                         C4824;
        const double C5072 = C5071 + (306 * xc_math::pow(C4805, 16) / 379209600. -
                                      240 * xc_math::pow(C4805, 14) / 30844800.) *
                                         C4824;
        const double C5073 = C5072 + (462 * xc_math::pow(C4805, 20) / 71610739200. -
                                      380 * xc_math::pow(C4805, 18) / 5029516800.) *
                                         C4824;
        const double C5074 = ((C4901 - 24 * xc_math::pow(C4805, 23) / 1089728640000.) * 0.0042 *
                                  C4781 * xc_math::pow(rhoB, C4781 - 1) +
                              0.0042 * xc_math::pow(rhoB, C4781) * C5073) -
                             C4824 * 0.0042 * xc_math::pow(rhoB, C4781) * 552 *
                                 xc_math::pow(C4805, 22) / 1089728640000.;
        const double C5075 =
            (C4781 * (C4781 - 1) * xc_math::pow(rhoB, C4781 - 2) *
                 (C4789 / 2. + 0.0042 * C4790 / C4798) +
             C4811 * 0.0042 * C4781 * xc_math::pow(rhoB, C4781 - 1) / C4798) -
            C4818 * C4781 * xc_math::pow(rhoB, C4781 - 1) * 0.0042 * C4790 / xc_math::pow(C4798, 2);
        const double C5076 =
            ((2 / 9. - 12 * xc_math::pow(C4805, 2) / 60.) + 30 * xc_math::pow(C4805, 4) / 420.) *
            C4824;
        const double C5077 =
            C5076 +
            (90 * xc_math::pow(C4805, 8) / 27720. - 56 * xc_math::pow(C4805, 6) / 3240.) * C4824;
        const double C5078 = C5077 + (182 * xc_math::pow(C4805, 12) / 2721600. -
                                      132 * xc_math::pow(C4805, 10) / 262080.) *
                                         C4824;
        const double C5079 = C5078 + (306 * xc_math::pow(C4805, 16) / 379209600. -
                                      240 * xc_math::pow(C4805, 14) / 30844800.) *
                                         C4824;
        const double C5080 = C5079 + (462 * xc_math::pow(C4805, 20) / 71610739200. -
                                      380 * xc_math::pow(C4805, 18) / 5029516800.) *
                                         C4824;
        const double C5081 =
            ((C4908 - 24 * xc_math::pow(C4805, 23) / 1089728640000.) * C5075 + C4903 * C5080) -
            C4824 * C4903 * 552 * xc_math::pow(C4805, 22) / 1089728640000.;
        const double C5082 = ((((C4989 * C4896 + C5068 * C4818) / xc_math::pow(C4798, 2) +
                                ((-C4818 * C4896 * 2 * C4798) / xc_math::pow(C4798, 4) -
                                 (-C4811 * C4902) / xc_math::pow(C4798, 2)) *
                                    C4818) -
                               C4982 * C4902 / C4798) -
                              C5074 * C4811 / C4798) -
                             C5081;
        const double C5083 =
            (C4781 * xc_math::pow(rhoB, C4781 - 1) * (C4789 / 2. + 0.0042 * C4790 / C4798) +
             C4811 * 0.0042 * xc_math::pow(rhoB, C4781) / C4798) -
            C4818 * xc_math::pow(rhoB, C4781) * 0.0042 * C4790 / xc_math::pow(C4798, 2);
        const double C5084 = (120 * xc_math::pow(C4805, 3) / 420. - 24 * C4805 / 60.) * C4824;
        const double C5085 =
            C5084 +
            (720 * xc_math::pow(C4805, 7) / 27720. - 336 * xc_math::pow(C4805, 5) / 3240.) * C4824;
        const double C5086 = C5085 + (2184 * xc_math::pow(C4805, 11) / 2721600. -
                                      1320 * xc_math::pow(C4805, 9) / 262080.) *
                                         C4824;
        const double C5087 = C5086 + (4896 * xc_math::pow(C4805, 15) / 379209600. -
                                      3360 * xc_math::pow(C4805, 13) / 30844800.) *
                                         C4824;
        const double C5088 = C5087 + (9240 * xc_math::pow(C4805, 19) / 71610739200. -
                                      6840 * xc_math::pow(C4805, 17) / 5029516800.) *
                                         C4824;
        const double C5089 =
            ((C4916 - 552 * xc_math::pow(C4805, 22) / 1089728640000.) * C5083 + C4911 * C5088) -
            C4824 * C4911 * 12144 * xc_math::pow(C4805, 21) / 1089728640000.;
        const double C5090 = (((((C5056 + C5023 * C4890 / xc_math::pow(C4798, 2)) +
                                 C5062 * C4851 / xc_math::pow(C4798, 2)) -
                                C4818 * C4851 * C4890 * 2 * C4798 / xc_math::pow(C4798, 4)) +
                               C4824 * C5082) -
                              xc_math::pow(C4824, 2) * C5089) +
                             ((C4910 - C4917 * C4824) - C4917 * C4824) * C4995;
        const double C5091 = ((2 * C4805 / 9. - 4 * xc_math::pow(C4805, 3) / 60.) +
                              6 * xc_math::pow(C4805, 5) / 420.) *
                             C4824;
        const double C5092 =
            C5091 +
            (10 * xc_math::pow(C4805, 9) / 27720. - 8 * xc_math::pow(C4805, 7) / 3240.) * C4824;
        const double C5093 = C5092 + (14 * xc_math::pow(C4805, 13) / 2721600. -
                                      12 * xc_math::pow(C4805, 11) / 262080.) *
                                         C4824;
        const double C5094 = C5093 + (18 * xc_math::pow(C4805, 17) / 379209600. -
                                      16 * xc_math::pow(C4805, 15) / 30844800.) *
                                         C4824;
        const double C5095 = C5094 + (22 * xc_math::pow(C4805, 21) / 71610739200. -
                                      20 * xc_math::pow(C4805, 19) / 5029516800.) *
                                         C4824;
        const double C5096 = ((C4923 - xc_math::pow(C4805, 24) / 1089728640000.) * 0.0042 * C4781 *
                                  xc_math::pow(rhoB, C4781 - 1) +
                              0.0042 * xc_math::pow(rhoB, C4781) * C5095) -
                             C4824 * 0.0042 * xc_math::pow(rhoB, C4781) * 24 *
                                 xc_math::pow(C4805, 23) / 1089728640000.;
        const double C5097 = ((2 * C4805 / 9. - 4 * xc_math::pow(C4805, 3) / 60.) +
                              6 * xc_math::pow(C4805, 5) / 420.) *
                             C4824;
        const double C5098 =
            C5097 +
            (10 * xc_math::pow(C4805, 9) / 27720. - 8 * xc_math::pow(C4805, 7) / 3240.) * C4824;
        const double C5099 = C5098 + (14 * xc_math::pow(C4805, 13) / 2721600. -
                                      12 * xc_math::pow(C4805, 11) / 262080.) *
                                         C4824;
        const double C5100 = C5099 + (18 * xc_math::pow(C4805, 17) / 379209600. -
                                      16 * xc_math::pow(C4805, 15) / 30844800.) *
                                         C4824;
        const double C5101 = C5100 + (22 * xc_math::pow(C4805, 21) / 71610739200. -
                                      20 * xc_math::pow(C4805, 19) / 5029516800.) *
                                         C4824;
        const double C5102 = ((C4929 - xc_math::pow(C4805, 24) / 1089728640000.) * 0.0042 * C4781 *
                                  (C4781 - 1) * xc_math::pow(rhoB, C4781 - 2) +
                              0.0042 * C4781 * xc_math::pow(rhoB, C4781 - 1) * C5101) -
                             C4824 * 0.0042 * C4781 * xc_math::pow(rhoB, C4781 - 1) * 24 *
                                 xc_math::pow(C4805, 23) / 1089728640000.;
        const double C5103 =
            ((2 / 9. - 12 * xc_math::pow(C4805, 2) / 60.) + 30 * xc_math::pow(C4805, 4) / 420.) *
            C4824;
        const double C5104 =
            C5103 +
            (90 * xc_math::pow(C4805, 8) / 27720. - 56 * xc_math::pow(C4805, 6) / 3240.) * C4824;
        const double C5105 = C5104 + (182 * xc_math::pow(C4805, 12) / 2721600. -
                                      132 * xc_math::pow(C4805, 10) / 262080.) *
                                         C4824;
        const double C5106 = C5105 + (306 * xc_math::pow(C4805, 16) / 379209600. -
                                      240 * xc_math::pow(C4805, 14) / 30844800.) *
                                         C4824;
        const double C5107 = C5106 + (462 * xc_math::pow(C4805, 20) / 71610739200. -
                                      380 * xc_math::pow(C4805, 18) / 5029516800.) *
                                         C4824;
        const double C5108 = ((C4935 - 24 * xc_math::pow(C4805, 23) / 1089728640000.) * 0.0042 *
                                  C4781 * xc_math::pow(rhoB, C4781 - 1) +
                              0.0042 * xc_math::pow(rhoB, C4781) * C5107) -
                             C4824 * 0.0042 * xc_math::pow(rhoB, C4781) * 552 *
                                 xc_math::pow(C4805, 22) / 1089728640000.;
        const double C5109 = ((((C4989 * C4924 + C5096 * C4818) / xc_math::pow(C4798, 2) +
                                (((-C4818 * C4924 * 2 * C4798) / xc_math::pow(C4798, 4) -
                                  (-C4930) / xc_math::pow(C4798, 2)) -
                                 (-C4824 * C4936) / xc_math::pow(C4798, 2)) *
                                    C4818) -
                               C5102 / C4798) -
                              C4995 * C4936 / C4798) -
                             C5108 * C4824 / C4798;
        const double C5110 = ((2 * C4805 / 9. - 4 * xc_math::pow(C4805, 3) / 60.) +
                              6 * xc_math::pow(C4805, 5) / 420.) *
                             C4824;
        const double C5111 =
            C5110 +
            (10 * xc_math::pow(C4805, 9) / 27720. - 8 * xc_math::pow(C4805, 7) / 3240.) * C4824;
        const double C5112 = C5111 + (14 * xc_math::pow(C4805, 13) / 2721600. -
                                      12 * xc_math::pow(C4805, 11) / 262080.) *
                                         C4824;
        const double C5113 = C5112 + (18 * xc_math::pow(C4805, 17) / 379209600. -
                                      16 * xc_math::pow(C4805, 15) / 30844800.) *
                                         C4824;
        const double C5114 = C5113 + (22 * xc_math::pow(C4805, 21) / 71610739200. -
                                      20 * xc_math::pow(C4805, 19) / 5029516800.) *
                                         C4824;
        const double C5115 = (((C4942 - xc_math::pow(C4805, 24) / 1089728640000.) * C4781 *
                                   xc_math::pow(rhoB, C4781 - 1) * 0.0042 * C4790 +
                               xc_math::pow(rhoB, C4781) * 0.0042 * C4790 * C5114) -
                              C4824 * xc_math::pow(rhoB, C4781) * 0.0042 * C4790 * 24 *
                                  xc_math::pow(C4805, 23) / 1089728640000.) +
                             (C4942 - xc_math::pow(C4805, 24) / 1089728640000.) * 0.0042 *
                                 xc_math::pow(rhoB, C4781) * C4811;
        const double C5116 = ((-C5115 * C4818 * 2 * C4798) / xc_math::pow(C4798, 4) -
                              C4989 * C4943 * 2 * C4798 / xc_math::pow(C4798, 4)) +
                             C4818 *
                                 (C4818 * C4943 * 2 * C4798 * 4 * xc_math::pow(C4798, 3) -
                                  xc_math::pow(C4798, 4) * 2 * C4818 * C4943) /
                                 xc_math::pow(C4798, 8);
        const double C5117 = ((2 * C4805 / 9. - 4 * xc_math::pow(C4805, 3) / 60.) +
                              6 * xc_math::pow(C4805, 5) / 420.) *
                             C4824;
        const double C5118 =
            C5117 +
            (10 * xc_math::pow(C4805, 9) / 27720. - 8 * xc_math::pow(C4805, 7) / 3240.) * C4824;
        const double C5119 = C5118 + (14 * xc_math::pow(C4805, 13) / 2721600. -
                                      12 * xc_math::pow(C4805, 11) / 262080.) *
                                         C4824;
        const double C5120 = C5119 + (18 * xc_math::pow(C4805, 17) / 379209600. -
                                      16 * xc_math::pow(C4805, 15) / 30844800.) *
                                         C4824;
        const double C5121 = C5120 + (22 * xc_math::pow(C4805, 21) / 71610739200. -
                                      20 * xc_math::pow(C4805, 19) / 5029516800.) *
                                         C4824;
        const double C5122 = (((C4949 - xc_math::pow(C4805, 24) / 1089728640000.) * C4781 *
                                   (C4781 - 1) * xc_math::pow(rhoB, C4781 - 2) * 0.0042 * C4790 +
                               C4781 * xc_math::pow(rhoB, C4781 - 1) * 0.0042 * C4790 * C5121) -
                              C4824 * C4781 * xc_math::pow(rhoB, C4781 - 1) * 0.0042 * C4790 * 24 *
                                  xc_math::pow(C4805, 23) / 1089728640000.) +
                             (C4949 - xc_math::pow(C4805, 24) / 1089728640000.) * 0.0042 * C4781 *
                                 xc_math::pow(rhoB, C4781 - 1) * C4811;
        const double C5123 = ((2 * C4805 / 9. - 4 * xc_math::pow(C4805, 3) / 60.) +
                              6 * xc_math::pow(C4805, 5) / 420.) *
                             C4824;
        const double C5124 =
            C5123 +
            (10 * xc_math::pow(C4805, 9) / 27720. - 8 * xc_math::pow(C4805, 7) / 3240.) * C4824;
        const double C5125 = C5124 + (14 * xc_math::pow(C4805, 13) / 2721600. -
                                      12 * xc_math::pow(C4805, 11) / 262080.) *
                                         C4824;
        const double C5126 = C5125 + (18 * xc_math::pow(C4805, 17) / 379209600. -
                                      16 * xc_math::pow(C4805, 15) / 30844800.) *
                                         C4824;
        const double C5127 = C5126 + (22 * xc_math::pow(C4805, 21) / 71610739200. -
                                      20 * xc_math::pow(C4805, 19) / 5029516800.) *
                                         C4824;
        const double C5128 = ((C4955 - xc_math::pow(C4805, 24) / 1089728640000.) * 0.0042 * C4781 *
                                  xc_math::pow(rhoB, C4781 - 1) +
                              0.0042 * xc_math::pow(rhoB, C4781) * C5127) -
                             C4824 * 0.0042 * xc_math::pow(rhoB, C4781) * 24 *
                                 xc_math::pow(C4805, 23) / 1089728640000.;
        const double C5129 = (((C4950 * 2 * C4798 / xc_math::pow(C4798, 4) -
                                (-C4811 * C4956 * 2 * C4798) / xc_math::pow(C4798, 4)) *
                                   C4818 -
                               C5122 / xc_math::pow(C4798, 2)) -
                              C4982 * C4956 / xc_math::pow(C4798, 2)) -
                             C5128 * C4811 / xc_math::pow(C4798, 2);
        const double C5130 =
            ((2 / 9. - 12 * xc_math::pow(C4805, 2) / 60.) + 30 * xc_math::pow(C4805, 4) / 420.) *
            C4824;
        const double C5131 =
            C5130 +
            (90 * xc_math::pow(C4805, 8) / 27720. - 56 * xc_math::pow(C4805, 6) / 3240.) * C4824;
        const double C5132 = C5131 + (182 * xc_math::pow(C4805, 12) / 2721600. -
                                      132 * xc_math::pow(C4805, 10) / 262080.) *
                                         C4824;
        const double C5133 = C5132 + (306 * xc_math::pow(C4805, 16) / 379209600. -
                                      240 * xc_math::pow(C4805, 14) / 30844800.) *
                                         C4824;
        const double C5134 = C5133 + (462 * xc_math::pow(C4805, 20) / 71610739200. -
                                      380 * xc_math::pow(C4805, 18) / 5029516800.) *
                                         C4824;
        const double C5135 = (((C4962 - 24 * xc_math::pow(C4805, 23) / 1089728640000.) * C4781 *
                                   xc_math::pow(rhoB, C4781 - 1) * 0.0042 * C4790 +
                               xc_math::pow(rhoB, C4781) * 0.0042 * C4790 * C5134) -
                              C4824 * xc_math::pow(rhoB, C4781) * 0.0042 * C4790 * 552 *
                                  xc_math::pow(C4805, 22) / 1089728640000.) +
                             (C4962 - 24 * xc_math::pow(C4805, 23) / 1089728640000.) * 0.0042 *
                                 xc_math::pow(rhoB, C4781) * C4811;
        const double C5136 = (((C5116 - C5129) + C4995 * C4963 / xc_math::pow(C4798, 2)) +
                              C5135 * C4824 / xc_math::pow(C4798, 2)) -
                             C4818 * C4824 * C4963 * 2 * C4798 / xc_math::pow(C4798, 4);
        const double C5137 = ((2 * C4805 / 9. - 4 * xc_math::pow(C4805, 3) / 60.) +
                              6 * xc_math::pow(C4805, 5) / 420.) *
                             C4824;
        const double C5138 =
            C5137 +
            (10 * xc_math::pow(C4805, 9) / 27720. - 8 * xc_math::pow(C4805, 7) / 3240.) * C4824;
        const double C5139 = C5138 + (14 * xc_math::pow(C4805, 13) / 2721600. -
                                      12 * xc_math::pow(C4805, 11) / 262080.) *
                                         C4824;
        const double C5140 = C5139 + (18 * xc_math::pow(C4805, 17) / 379209600. -
                                      16 * xc_math::pow(C4805, 15) / 30844800.) *
                                         C4824;
        const double C5141 = C5140 + (22 * xc_math::pow(C4805, 21) / 71610739200. -
                                      20 * xc_math::pow(C4805, 19) / 5029516800.) *
                                         C4824;
        const double C5142 = ((C4969 - xc_math::pow(C4805, 24) / 1089728640000.) * 0.0042 * C4781 *
                                  xc_math::pow(rhoB, C4781 - 1) +
                              0.0042 * xc_math::pow(rhoB, C4781) * C5141) -
                             C4824 * 0.0042 * xc_math::pow(rhoB, C4781) * 24 *
                                 xc_math::pow(C4805, 23) / 1089728640000.;
        const double C5143 =
            ((((((C5090 + C4811 * C5109) + C4937 * C4982) + C4818 * C5136) + C4964 * C4989) -
              C5016 * C4970 / C4798) -
             C5142 * C4844 / C4798) +
            C4818 * C4844 * C4970 / xc_math::pow(C4798, 2);
        const double C5144 =
            (C4781 * xc_math::pow(rhoB, C4781 - 1) * (C4789 / 2. + 0.0042 * C4790 / C4798) +
             C4811 * 0.0042 * xc_math::pow(rhoB, C4781) / C4798) -
            C4818 * xc_math::pow(rhoB, C4781) * 0.0042 * C4790 / xc_math::pow(C4798, 2);
        const double C5145 =
            ((2 / 9. - 12 * xc_math::pow(C4805, 2) / 60.) + 30 * xc_math::pow(C4805, 4) / 420.) *
            C4824;
        const double C5146 =
            C5145 +
            (90 * xc_math::pow(C4805, 8) / 27720. - 56 * xc_math::pow(C4805, 6) / 3240.) * C4824;
        const double C5147 = C5146 + (182 * xc_math::pow(C4805, 12) / 2721600. -
                                      132 * xc_math::pow(C4805, 10) / 262080.) *
                                         C4824;
        const double C5148 = C5147 + (306 * xc_math::pow(C4805, 16) / 379209600. -
                                      240 * xc_math::pow(C4805, 14) / 30844800.) *
                                         C4824;
        const double C5149 = C5148 + (462 * xc_math::pow(C4805, 20) / 71610739200. -
                                      380 * xc_math::pow(C4805, 18) / 5029516800.) *
                                         C4824;
        const double C5150 =
            ((C4977 - 24 * xc_math::pow(C4805, 23) / 1089728640000.) * C5144 + C4972 * C5149) -
            C4824 * C4972 * 552 * xc_math::pow(C4805, 22) / 1089728640000.;
        tensor.upper[3] = (C5143 - C4857 * C5150) - C4978 * C5029;

        const double C5151 = 4. * Pi;
        const double C5152 = 9. * Pi;
        const double C5153 = rhoB + 1e-16;
        const double C5154 = -2. / 3.;
        const double C5155 = 1. / 3.;
        const double C5156 = 4. / 3.;
        const double C5157 = 5. / 3.;
        const double C5158 = 8. / 3.;
        const double C5159 = 9. / 3.;
        const double C5160 = 12. / 3.;
        const double C5161 = 24. / 3.;
        const double C5162 = xc_math::sqrt(sigmaBb);
        const double C5163 = 2 * C5162;
        const double C5164 = 3. / C5151;
        const double C5165 = xc_math::pow(C5153, C5154);
        const double C5166 = xc_math::pow(C5153, C5155);
        const double C5167 = xc_math::pow(C5153, C5156);
        const double C5168 = xc_math::pow(C5153, C5157);
        const double C5169 = xc_math::pow(C5153, C5158);
        const double C5170 = xc_math::pow(C5153, C5159);
        const double C5171 = xc_math::pow(C5153, C5160);
        const double C5172 = xc_math::pow(C5153, C5161);
        const double C5173 = xc_math::pow(rhoB, C5155);
        const double C5174 = xc_math::pow(rhoB, C5156);
        const double C5175 = 2. * C5169;
        const double C5176 = 3. * C5169;
        const double C5177 = 4. * C5165;
        const double C5178 = 4. * C5166;
        const double C5179 = 4. * C5173;
        const double C5180 = 16. * C5168;
        const double C5181 = 24. * C5168;
        const double C5182 = C5166 * sigmaBb;
        const double C5183 = sigmaBb * C5165;
        const double C5184 = C5162 / C5167;
        const double C5185 = xc_math::pow(C5164, C5155);
        const double C5186 = -8. * C5182;
        const double C5187 = -8. * C5183;
        const double C5188 = -0.0672 * C5182;
        const double C5189 = 3. * C5185;
        const double C5190 = C5162 * C5177;
        const double C5191 = C5162 * C5178;
        const double C5192 = C5167 * C5176;
        const double C5193 = C5167 * C5181;
        const double C5194 = C5169 * C5178;
        const double C5195 = excgrid::internal::AsinhOverX(C5184);
        const double C5196 = excgrid::internal::AsinhOverXDerivX2(C5184);
        const double C5197 = excgrid::internal::AsinhOverXDeriv2X2(C5184);
        const double C5198 = xc_math::pow(C5184, 2);
        const double C5199 = 0.0084 * C5198;
        const double C5200 = 3. * C5194;
        const double C5201 = C5171 * C5192;
        const double C5202 = C5195 * C5186;
        const double C5203 = C5195 * C5187;
        const double C5204 = C5196 * C5163;
        const double C5205 = C5197 * C5163;
        const double C5206 = C5198 * C5195;
        const double C5207 = C5198 + 1.;
        const double C5208 = xc_math::pow(C5192, 2);
        const double C5209 = 0.0252 * C5206;
        const double C5210 = 3. * C5201;
        const double C5211 = C5204 * C5190;
        const double C5212 = C5204 * C5191;
        const double C5213 = C5205 * C5191;
        const double C5214 = C5193 + C5200;
        const double C5215 = C5202 / C5192;
        const double C5216 = C5203 / 3.;
        const double C5217 = xc_math::sqrt(C5207);
        const double C5218 = 2 * C5217;
        const double C5219 = C5170 * C5212;
        const double C5220 = C5182 * C5212;
        const double C5221 = C5202 * C5214;
        const double C5222 = C5209 + 1.;
        const double C5223 = 1. / C5217;
        const double C5224 = C5211 / 3.;
        const double C5225 = C5212 / 3.;
        const double C5226 = C5213 / 3.;
        const double C5227 = 2. * C5222;
        const double C5228 = 8. * C5220;
        const double C5229 = 12. * C5219;
        const double C5230 = C5192 * C5218;
        const double C5231 = C5222 * C5188;
        const double C5232 = C5195 + C5223;
        const double C5233 = -C5225;
        const double C5234 = -C5226;
        const double C5235 = C5199 / C5222;
        const double C5236 = C5221 / 3.;
        const double C5237 = xc_math::pow(C5222, 2);
        const double C5238 = C5198 * C5232;
        const double C5239 = C5230 * C5207;
        const double C5240 = C5232 * C5186;
        const double C5241 = C5237 * C5175;
        const double C5242 = C5237 * C5180;
        const double C5243 = C5189 + C5235;
        const double C5244 = C5228 / C5210;
        const double C5245 = C5229 / 9.;
        const double C5246 = C5231 / C5192;
        const double C5247 = C5233 / C5171;
        const double C5248 = C5234 / C5171;
        const double C5249 = 0.0252 * C5238;
        const double C5250 = C5198 * C5247;
        const double C5251 = C5247 * C5186;
        const double C5252 = C5248 * C5163;
        const double C5253 = C5152 / C5243;
        const double C5254 = C5186 / C5239;
        const double C5255 = C5240 / C5192;
        const double C5256 = C5242 / 3.;
        const double C5257 = xc_math::pow(C5243, 2);
        const double C5258 = C5252 * C5191;
        const double C5259 = C5216 + C5251;
        const double C5260 = C5250 + C5215;
        const double C5261 = C5227 - C5249;
        const double C5262 = C5247 - C5254;
        const double C5263 = xc_math::sqrt(C5253);
        const double C5264 = 0.0252 * C5260;
        const double C5265 = 0.0504 * C5260;
        const double C5266 = 2 * C5263;
        const double C5267 = C5174 * C5261;
        const double C5268 = C5192 * C5259;
        const double C5269 = C5198 * C5262;
        const double C5270 = C5260 * C5222;
        const double C5271 = C5261 * C5179;
        const double C5272 = C5262 * C5186;
        const double C5273 = C5263 * C5165;
        const double C5274 = C5263 * C5166;
        const double C5275 = C5224 + C5258;
        const double C5276 = 0.0042 * C5267;
        const double C5277 = 2. * C5274;
        const double C5278 = C5171 * C5275;
        const double C5279 = C5198 * C5264;
        const double C5280 = C5257 * C5266;
        const double C5281 = C5270 * C5175;
        const double C5282 = C5270 * C5180;
        const double C5283 = C5269 + C5255;
        const double C5284 = C5268 - C5236;
        const double C5285 = C5271 / 3.;
        const double C5286 = C5273 / 3.;
        const double C5287 = 0.0084 * C5279;
        const double C5288 = 0.0252 * C5283;
        const double C5289 = 0.0504 * C5281;
        const double C5290 = C5237 * C5280;
        const double C5291 = 0.33 / C5277;
        const double C5292 = C5278 / 3.;
        const double C5293 = C5284 / C5208;
        const double C5294 = xc_math::pow(C5277, 2);
        const double C5295 = C5256 + C5289;
        const double C5296 = C5245 - C5292;
        const double C5297 = C5246 - C5287;
        const double C5298 = C5265 - C5288;
        const double C5299 = excgrid::internal::SrB88B0(C5291);
        const double C5300 = excgrid::internal::SrB88B1(C5291);
        const double C5301 = C5174 * C5298;
        const double C5302 = C5198 * C5296;
        const double C5303 = C5298 * C5179;
        const double C5304 = C5299 * C5276;
        const double C5305 = Pi * C5297;
        const double C5306 = 9. * C5305;
        const double C5307 = C5301 + C5285;
        const double C5308 = C5302 / C5172;
        const double C5309 = 0.0042 * C5307;
        const double C5310 = C5166 * C5306;
        const double C5311 = C5308 + C5244;
        const double C5312 = C5299 * C5309;
        const double C5313 = C5311 + C5293;
        const double C5314 = C5310 / C5290;
        const double C5315 = C5286 - C5314;
        const double C5316 = 0.66 * C5315;
        const double C5317 = C5300 * C5316;
        const double C5318 = -C5317;
        const double C5319 = C5318 / C5294;
        const double C5320 = C5319 * C5276;
        const double C5321 = C5312 + C5320;
        tensor.upper[22] =
            -(xc_math::pow(C5241, 2) *
                  ((C5241 *
                        ((C5299 * 0.0042 *
                              ((C5174 * (0.0504 * C5313 -
                                         0.0252 * ((C5198 * (C5296 / C5172 -
                                                             (C5239 * C5187 / 3. -
                                                              -8. * C5182 *
                                                                  (C5230 * C5186 / C5192 +
                                                                   (C5192 * -16. * C5182 / C5230 +
                                                                    2 * C5217 * C5214 / 3.) *
                                                                       C5207)) /
                                                                 xc_math::pow(C5239, 2)) +
                                                    C5272 / C5192) +
                                                   (C5192 * (C5232 * C5187 / 3. + C5272) -
                                                    C5240 * C5214 / 3.) /
                                                       C5208)) +
                                C5303 / 3.) +
                               (C5261 * 4. * xc_math::pow(rhoB, C5154) / 3. + C5303) / 3.) +
                          C5319 * C5309) +
                         (-0.0042 * C5307 * C5317 / C5294 +
                          0.0042 * C5267 *
                              (C5317 * 4. * C5315 * C5277 -
                               C5294 *
                                   (C5300 * 0.66 *
                                        ((C5263 * -2. * xc_math::pow(C5153, -5. / 3.) / 3. -
                                          C5165 * C5306 / C5290) /
                                             3. -
                                         (C5290 * (C5166 * 9. * Pi *
                                                       ((C5192 * (C5222 * -0.0672 * C5183 / 3. +
                                                                  0.0252 * C5260 * C5188) -
                                                         C5231 * C5214 / 3.) /
                                                            C5208 -
                                                        0.0084 * (C5198 * 0.0252 * C5313 +
                                                                  0.0252 * C5260 * C5186 / C5192)) +
                                                   9. * C5305 * C5165 / 3.) -
                                          C5310 * (C5237 * (C5257 * -18. * C5305 / C5290 +
                                                            2 * C5263 * C5243 * 2 * C5297 / C5237) +
                                                   0.0504 * C5270 * C5280)) /
                                             xc_math::pow(C5290, 2)) +
                                    (-excgrid::internal::SrB88B2(C5291) * C5316) / C5294 * C5316)) /
                              xc_math::pow(C5277, 4))) +
                    C5295 * C5321) -
                   (C5304 *
                        ((C5237 * 80. * xc_math::pow(C5153, 2. / 3.) / 3. + 0.0504 * C5282) / 3. +
                         0.0504 * (C5282 / 3. + (C5260 * C5264 + C5313 * C5222) * C5175)) +
                    C5321 * C5295)) -
              (C5241 * C5321 - C5304 * C5295) * 2 * C5295 * C5241) /
            xc_math::pow(C5241, 4);

        const double C5322 = 4. * Pi;
        const double C5323 = 9. * Pi;
        const double C5324 = rhoB + 1e-16;
        const double C5325 = sigmaBb + SigmaGuard;
        const double C5326 = -2. / 3.;
        const double C5327 = 1. / 3.;
        const double C5328 = 4. / 3.;
        const double C5329 = 5. / 3.;
        const double C5330 = 8. / 3.;
        const double C5331 = 12. / 3.;
        const double C5332 = 3. / C5322;
        const double C5333 = xc_math::sqrt(C5325);
        const double C5334 = xc_math::pow(C5324, C5326);
        const double C5335 = xc_math::pow(C5324, C5327);
        const double C5336 = xc_math::pow(C5324, C5328);
        const double C5337 = xc_math::pow(C5324, C5329);
        const double C5338 = xc_math::pow(C5324, C5330);
        const double C5339 = xc_math::pow(C5324, C5331);
        const double C5340 = xc_math::pow(rhoB, C5327);
        const double C5341 = xc_math::pow(rhoB, C5328);
        const double C5342 = -8. * C5335;
        const double C5343 = 0.0084 * C5333;
        const double C5344 = 2 * C5333;
        const double C5345 = 2. * C5338;
        const double C5346 = 3. * C5338;
        const double C5347 = 3. * C5339;
        const double C5348 = 4. * C5335;
        const double C5349 = 4. * C5340;
        const double C5350 = 16. * C5337;
        const double C5351 = C5333 * C5338;
        const double C5352 = C5335 * sigmaBb;
        const double C5353 = C5333 / C5336;
        const double C5354 = xc_math::pow(C5332, C5327);
        const double C5355 = -8. * C5352;
        const double C5356 = -0.0672 * C5352;
        const double C5357 = 2 * C5351;
        const double C5358 = 3. * C5354;
        const double C5359 = C5333 * C5348;
        const double C5360 = C5336 * C5346;
        const double C5361 = C5339 * C5351;
        const double C5362 = excgrid::internal::AsinhOverX(C5353);
        const double C5363 = excgrid::internal::AsinhOverXDerivX2(C5353);
        const double C5364 = excgrid::internal::AsinhOverXDeriv2X2(C5353);
        const double C5365 = xc_math::pow(C5353, 2);
        const double C5366 = 0.0084 * C5365;
        const double C5367 = C5362 * C5333;
        const double C5368 = C5362 * C5342;
        const double C5369 = C5362 * C5355;
        const double C5370 = C5363 * C5344;
        const double C5371 = C5364 * C5344;
        const double C5372 = C5365 * C5362;
        const double C5373 = C5365 + 1.;
        const double C5374 = C5363 / C5333;
        const double C5375 = 0.0252 * C5372;
        const double C5376 = C5370 * C5348;
        const double C5377 = C5370 * C5359;
        const double C5378 = C5367 / C5351;
        const double C5379 = C5369 / C5360;
        const double C5380 = C5370 / C5357;
        const double C5381 = C5371 / C5357;
        const double C5382 = xc_math::sqrt(C5373);
        const double C5383 = 2 * C5382;
        const double C5384 = C5333 * C5377;
        const double C5385 = C5365 * C5380;
        const double C5386 = C5380 * C5355;
        const double C5387 = C5381 * C5344;
        const double C5388 = C5375 + 1.;
        const double C5389 = 1. / C5382;
        const double C5390 = C5376 / C5344;
        const double C5391 = C5377 / 3.;
        const double C5392 = 2. * C5388;
        const double C5393 = C5351 * C5383;
        const double C5394 = C5360 * C5383;
        const double C5395 = C5388 * C5343;
        const double C5396 = C5388 * C5356;
        const double C5397 = C5362 + C5389;
        const double C5398 = C5368 + C5386;
        const double C5399 = C5374 + C5387;
        const double C5400 = C5385 + C5378;
        const double C5401 = -C5391;
        const double C5402 = C5366 / C5388;
        const double C5403 = C5384 / 3.;
        const double C5404 = xc_math::pow(C5388, 2);
        const double C5405 = 0.0252 * C5400;
        const double C5406 = 0.0504 * C5400;
        const double C5407 = C5365 * C5397;
        const double C5408 = C5393 * C5373;
        const double C5409 = C5394 * C5373;
        const double C5410 = C5397 * C5333;
        const double C5411 = C5397 * C5355;
        const double C5412 = C5399 * C5359;
        const double C5413 = C5400 * C5388;
        const double C5414 = C5404 * C5345;
        const double C5415 = C5404 * C5350;
        const double C5416 = C5358 + C5402;
        const double C5417 = -C5403;
        const double C5418 = C5395 / C5351;
        const double C5419 = C5396 / C5360;
        const double C5420 = C5398 / C5360;
        const double C5421 = C5401 / C5339;
        const double C5422 = 0.0252 * C5407;
        const double C5423 = C5365 * C5405;
        const double C5424 = C5365 * C5421;
        const double C5425 = C5413 * C5345;
        const double C5426 = C5390 + C5412;
        const double C5427 = C5323 / C5416;
        const double C5428 = C5333 / C5408;
        const double C5429 = C5355 / C5409;
        const double C5430 = C5410 / C5351;
        const double C5431 = C5411 / C5360;
        const double C5432 = C5415 / 3.;
        const double C5433 = C5417 / C5361;
        const double C5434 = xc_math::pow(C5416, 2);
        const double C5435 = 0.0084 * C5423;
        const double C5436 = C5365 * C5426;
        const double C5437 = C5424 + C5379;
        const double C5438 = C5380 - C5428;
        const double C5439 = C5392 - C5422;
        const double C5440 = C5421 - C5429;
        const double C5441 = xc_math::sqrt(C5427);
        const double C5442 = 0.0252 * C5437;
        const double C5443 = 0.0504 * C5437;
        const double C5444 = 2 * C5441;
        const double C5445 = C5341 * C5439;
        const double C5446 = C5365 * C5438;
        const double C5447 = C5365 * C5440;
        const double C5448 = C5437 * C5388;
        const double C5449 = C5439 * C5349;
        const double C5450 = C5441 * C5334;
        const double C5451 = C5441 * C5335;
        const double C5452 = C5418 - C5435;
        const double C5453 = C5436 / C5347;
        const double C5454 = 0.0042 * C5445;
        const double C5455 = 2. * C5451;
        const double C5456 = C5365 * C5442;
        const double C5457 = C5434 * C5444;
        const double C5458 = C5448 * C5345;
        const double C5459 = Pi * C5452;
        const double C5460 = C5446 + C5430;
        const double C5461 = C5447 + C5431;
        const double C5462 = C5433 - C5453;
        const double C5463 = C5449 / 3.;
        const double C5464 = C5450 / 3.;
        const double C5465 = 0.0084 * C5456;
        const double C5466 = 0.0252 * C5460;
        const double C5467 = 0.0252 * C5461;
        const double C5468 = 0.0504 * C5458;
        const double C5469 = 9. * C5459;
        const double C5470 = C5404 * C5457;
        const double C5471 = C5462 + C5420;
        const double C5472 = 0.33 / C5455;
        const double C5473 = xc_math::pow(C5455, 2);
        const double C5474 = C5335 * C5469;
        const double C5475 = C5432 + C5468;
        const double C5476 = C5406 - C5466;
        const double C5477 = C5419 - C5465;
        const double C5478 = C5443 - C5467;
        const double C5479 = excgrid::internal::SrB88B0(C5472);
        const double C5480 = excgrid::internal::SrB88B1(C5472);
        const double C5481 = -0.66 * C5474;
        const double C5482 = C5341 * C5476;
        const double C5483 = C5341 * C5478;
        const double C5484 = C5479 * C5454;
        const double C5485 = Pi * C5477;
        const double C5486 = 9. * C5485;
        const double C5487 = C5480 * C5481;
        const double C5488 = C5483 + C5463;
        const double C5489 = 0.0042 * C5488;
        const double C5490 = C5335 * C5486;
        const double C5491 = C5487 / C5470;
        const double C5492 = C5479 * C5489;
        const double C5493 = -C5491;
        const double C5494 = C5490 / C5470;
        const double C5495 = C5464 - C5494;
        const double C5496 = C5493 / C5473;
        const double C5497 = 0.66 * C5495;
        const double C5498 = C5480 * C5497;
        const double C5499 = -C5498;
        const double C5500 = C5499 / C5473;
        const double C5501 = C5500 * C5454;
        const double C5502 = C5492 + C5501;
        tensor.upper[31] =
            -(xc_math::pow(C5414, 2) *
                  ((C5414 *
                        ((C5479 * 0.0042 *
                              (C5341 * (0.0504 * C5471 -
                                        0.0252 * ((C5365 * ((-C5426 / 3.) / C5339 -
                                                            (C5409 * C5342 -
                                                             -8. * C5352 *
                                                                 (C5394 * C5333 / C5351 +
                                                                  C5373 * C5360 * C5344 / C5393)) /
                                                                xc_math::pow(C5409, 2)) +
                                                   C5440 * C5333 / C5351) +
                                                  (C5397 * C5342 + C5438 * C5355) / C5360)) +
                               C5476 * C5349 / 3.) +
                          C5496 * C5489) +
                         (-0.0042 * C5482 * C5498 / C5473 +
                          0.0042 * C5445 *
                              (C5498 * 2. * C5451 * -4. * C5474 / C5470 -
                               C5473 *
                                   (C5480 * 0.66 *
                                        ((-C5334 * C5469 / C5404) / (3. * C5457) -
                                         (C5470 * C5335 * 9. * Pi *
                                              ((C5388 * -0.0672 * C5335 + 0.0252 * C5400 * C5356) /
                                                   C5360 -
                                               0.0084 * (C5365 * 0.0252 * C5471 +
                                                         0.0252 * C5437 * C5333 / C5351)) -
                                          C5490 * (C5404 * (C5434 * -18. * C5459 / C5470 +
                                                            2 * C5441 * C5416 * 2 * C5452 / C5404) +
                                                   0.0504 * C5413 * C5457)) /
                                             xc_math::pow(C5470, 2)) +
                                    (-excgrid::internal::SrB88B2(C5472) * C5481 / C5470) / C5473 *
                                        C5497)) /
                              xc_math::pow(C5455, 4))) +
                    0.0504 * C5425 * C5502) -
                   (C5484 * (0.0504 * C5413 * C5350 / 3. +
                             0.0504 * (C5437 * C5405 + C5471 * C5388) * C5345) +
                    (C5479 * 0.0042 * C5482 + C5496 * C5454) * C5475)) -
              (C5414 * C5502 - C5484 * C5475) * 0.1008 * C5425 * C5414) /
            xc_math::pow(C5414, 4);

        const double C5503 = 4. * Pi;
        const double C5504 = 9. * Pi;
        const double C5505 = rhoB + 1e-16;
        const double C5506 = 1. / 3.;
        const double C5507 = 4. / 3.;
        const double C5508 = 8. / 3.;
        const double C5509 = 16. / 3.;
        const double C5510 = xc_math::sqrt(sigmaBb);
        const double C5511 = 3. / C5503;
        const double C5512 = xc_math::pow(C5505, C5506);
        const double C5513 = xc_math::pow(C5505, C5507);
        const double C5514 = xc_math::pow(C5505, C5508);
        const double C5515 = xc_math::pow(C5505, C5509);
        const double C5516 = xc_math::pow(rhoB, C5507);
        const double C5517 = 2. * C5514;
        const double C5518 = C5510 / C5513;
        const double C5519 = xc_math::pow(C5511, C5506);
        const double C5520 = 3. * C5519;
        const double C5521 = excgrid::internal::AsinhOverX(C5518);
        const double C5522 = excgrid::internal::AsinhOverXDerivX2(C5518);
        const double C5523 = excgrid::internal::AsinhOverXDeriv2X2(C5518);
        const double C5524 = xc_math::pow(C5518, 2);
        const double C5525 = 0.0084 * C5524;
        const double C5526 = C5524 * C5521;
        const double C5527 = C5524 + 1.;
        const double C5528 = C5521 / C5514;
        const double C5529 = C5522 / C5514;
        const double C5530 = C5522 / C5515;
        const double C5531 = C5523 / C5514;
        const double C5532 = 0.0252 * C5526;
        const double C5533 = C5524 * C5529;
        const double C5534 = C5524 * C5531;
        const double C5535 = C5529 / C5514;
        const double C5536 = xc_math::sqrt(C5527);
        const double C5537 = C5527 * C5536;
        const double C5538 = C5532 + 1.;
        const double C5539 = C5533 + C5528;
        const double C5540 = 1. / C5536;
        const double C5541 = C5534 / C5514;
        const double C5542 = 0.0084 * C5538;
        const double C5543 = 0.0252 * C5539;
        const double C5544 = 0.0504 * C5539;
        const double C5545 = 2. * C5538;
        const double C5546 = C5537 * 2;
        const double C5547 = C5539 * C5538;
        const double C5548 = C5521 + C5540;
        const double C5549 = C5541 + C5530;
        const double C5550 = C5525 / C5538;
        const double C5551 = xc_math::pow(C5538, 2);
        const double C5552 = C5524 * C5543;
        const double C5553 = C5524 * C5548;
        const double C5554 = C5546 * C5514;
        const double C5555 = C5547 * C5517;
        const double C5556 = C5551 * C5517;
        const double C5557 = C5520 + C5550;
        const double C5558 = C5549 + C5535;
        const double C5559 = C5542 / C5514;
        const double C5560 = C5548 / C5514;
        const double C5561 = 0.0084 * C5552;
        const double C5562 = 0.0252 * C5553;
        const double C5563 = 0.0504 * C5555;
        const double C5564 = 1 / C5554;
        const double C5565 = C5504 / C5557;
        const double C5566 = xc_math::pow(C5557, 2);
        const double C5567 = C5529 - C5564;
        const double C5568 = C5545 - C5562;
        const double C5569 = C5559 - C5561;
        const double C5570 = xc_math::sqrt(C5565);
        const double C5571 = 2 * C5570;
        const double C5572 = C5516 * C5568;
        const double C5573 = C5524 * C5567;
        const double C5574 = C5570 * C5512;
        const double C5575 = Pi * C5569;
        const double C5576 = C5567 / C5514;
        const double C5577 = 0.0042 * C5572;
        const double C5578 = 2. * C5574;
        const double C5579 = 9. * C5575;
        const double C5580 = C5566 * C5571;
        const double C5581 = C5573 + C5560;
        const double C5582 = 0.0252 * C5581;
        const double C5583 = C5512 * C5579;
        const double C5584 = C5551 * C5580;
        const double C5585 = 0.33 / C5578;
        const double C5586 = xc_math::pow(C5578, 2);
        const double C5587 = -0.66 * C5583;
        const double C5588 = C5544 - C5582;
        const double C5589 = excgrid::internal::SrB88B0(C5585);
        const double C5590 = excgrid::internal::SrB88B1(C5585);
        const double C5591 = xc_math::pow(C5584, 2);
        const double C5592 = C5516 * C5588;
        const double C5593 = C5589 * C5577;
        const double C5594 = C5590 * C5587;
        const double C5595 = 0.0042 * C5592;
        const double C5596 = C5594 / C5584;
        const double C5597 = C5589 * C5595;
        const double C5598 = -C5596;
        const double C5599 = C5598 / C5586;
        const double C5600 = C5599 * C5577;
        const double C5601 = C5597 + C5600;
        tensor.upper[34] =
            -(xc_math::pow(C5556, 2) *
                  ((C5556 *
                        ((C5589 * 0.0042 * C5516 *
                              (0.0504 * C5558 -
                               0.0252 *
                                   ((C5524 * (C5531 / C5514 -
                                              (-2 * (C5527 / (C5536 * 2 * C5514) + C5536 / C5514) *
                                               C5514) /
                                                  xc_math::pow(C5554, 2)) +
                                     C5576) +
                                    C5576)) +
                          C5599 * C5595) +
                         (-0.0042 * C5592 * C5594 / (C5584 * C5586) +
                          0.0042 * C5572 *
                              (2. * C5574 * -4. * C5583 * C5594 / C5591 -
                               C5586 *
                                   (C5584 * (C5590 * -0.66 * C5512 * 9. * Pi *
                                                 (0.00021168 * C5539 / C5514 -
                                                  0.0084 * (C5524 * 0.0252 * C5558 +
                                                            C5539 * 0.0252 / C5514)) +
                                             (-excgrid::internal::SrB88B2(C5585) * C5587 / C5584) /
                                                 C5586 * C5587) -
                                    C5594 * (C5551 * (C5569 * Pi * -18. / (C5570 * 2 * C5551) +
                                                      2 * C5570 * C5557 * 2 * C5569 / C5551) +
                                             0.0504 * C5547 * C5580)) /
                                   C5591) /
                              xc_math::pow(C5578, 4))) +
                    0.0504 * C5555 * C5601) -
                   (C5593 * 0.0504 * (C5539 * C5543 + C5558 * C5538) * C5517 + C5601 * C5563)) -
              (C5556 * C5601 - C5593 * C5563) * 0.1008 * C5555 * C5556) /
            xc_math::pow(C5556, 4);
    }
}

} // namespace excgrid::device::kernels
