// Measure the lowest vertex of each actual shoe at support, not just the
// target of its gait. Also test the camera centre against the same tidal field.
#include "air.hpp"
int main() {
  Shoal land(37);
  printf("shot,frame,eye_above_m,people,supports,reference_height_m,above_tide_"
         "m,max_sole_gap_m,max_motion_m\n");
  vector<V> previous;
  for (int shot = 1; shot <= 4; ++shot) {
    for (int i = 0; i < 192; i++) {
      float seconds = i / 24.f;
      Tide tide(10.5f, 17, (shot - 1) * 8 + seconds, 37);
      Lens lens(shot, seconds, tide.w, tide.h);
      V p = lens.eye;
      float eye = p.z - max(tide.sample(p.x, p.y).z, land.ground(p.x, p.y));
      if (eye <= 0)
        return 2;
      if (shot != 3) {
        printf("%d,%d,%f,0,0,,,,\n", shot, i, eye);
        continue;
      }
      Procession line(tide, land, true);
      int supports = 0, feet = 0;
      float air = 999, err = 0, travel = 0;
      float height = 0;
      vector<V> now;
      // The first and last points of each ellipsoid are axial poles; its
      // colour at the first pole is multiplied by .74 in Mesh::oval.
      for (int j = 0; j < int(line.m.v.size()); ++j) {
        auto a = line.m.v[j];
        if (len(a.c - rgb(0x3f2613) * .74f) > 1.e-7f)
          continue;
        V q = line.feet.at(feet++);
        float ground = land.ground(q.x, q.y);
        air = min(air, ground - tide.sample(q.x, q.y).z);
        V low = a.p;
        for (int k = 0; k < 26; k++) {
          V b = line.m.v.at(j + k).p;
          if (b.z < low.z)
            low = b;
        }
        if (feet == 1) {
          for (int k = 0; k < j; k++)
            height = max(height, line.m.v[k].p.z - ground);
        }
        now.push_back(low);
        if (!previous.empty())
          travel = max(travel, len(low - previous.at(feet - 1)));
        if (q.z - ground < 1.e-6f) {
          err = max(err, abs(low.z - land.ground(low.x, low.y)));
          supports++;
        }
      }
      previous = now;
      printf("%d,%d,%f,%d,%d,%f,%f,%f,%f\n", shot, i, eye, feet / 2, supports,
             height, air, err, travel);
      if (feet != int(line.feet.size()) || supports < feet / 2 || air <= 0 ||
          err > .01 || travel > .2f)
        return 3;
    }
  }
}
