#include "prs/ray_shooter.hpp"

int main() {
    const prs::RayShooter room({{0, 0}, {4, 0}, {4, 3}, {0, 3}});
    const prs::Hit hit = room.shoot(prs::Point(1, 1), prs::Point(1, 0));
    return hit.t == 3 && hit.foot == prs::Point(4, 1) && hit.kind == prs::Hit::Edge && hit.index == 1 ? 0 : 1;
}
