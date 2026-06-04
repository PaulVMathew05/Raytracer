// ============================================================================
//  A complete ray tracer in one file.
//  Produces the classic "Ray Tracing in One Weekend" cover scene:
//  a field of random matte / metal / glass spheres under a blue sky,
//  shot with a real camera that has depth-of-field.
//
//  Build:  clang++ -std=c++17 -O3 main.cpp -o raytracer
//  Run:    ./raytracer > image.ppm
//  View:   magick image.ppm image.png && open image.png
//
//  Progress is printed to stderr so it won't corrupt the image on stdout.
// ============================================================================

#include <iostream>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <vector>
#include <memory>

const double INF = std::numeric_limits<double>::infinity();
const double PI  = 3.1415926535897932385;

inline double deg2rad(double d) { return d * PI / 180.0; }

// ---------------------------------------------------------------------------
//  Random number helpers
// ---------------------------------------------------------------------------
inline double random_double() {
    return std::rand() / (RAND_MAX + 1.0);          // [0,1)
}
inline double random_double(double lo, double hi) {
    return lo + (hi - lo) * random_double();
}

// ---------------------------------------------------------------------------
//  vec3 : a 3D vector, point, or color
// ---------------------------------------------------------------------------
struct vec3 {
    double x, y, z;
    vec3() : x(0), y(0), z(0) {}
    vec3(double x, double y, double z) : x(x), y(y), z(z) {}

    vec3 operator-() const { return vec3(-x, -y, -z); }
    vec3 operator+(const vec3& b) const { return vec3(x+b.x, y+b.y, z+b.z); }
    vec3 operator-(const vec3& b) const { return vec3(x-b.x, y-b.y, z-b.z); }
    vec3 operator*(const vec3& b) const { return vec3(x*b.x, y*b.y, z*b.z); }
    vec3 operator*(double t) const { return vec3(x*t, y*t, z*t); }
    vec3 operator/(double t) const { return *this * (1.0 / t); }

    double dot(const vec3& b) const { return x*b.x + y*b.y + z*b.z; }
    vec3 cross(const vec3& b) const {
        return vec3(y*b.z - z*b.y, z*b.x - x*b.z, x*b.y - y*b.x);
    }
    double length_squared() const { return dot(*this); }
    double length() const { return std::sqrt(length_squared()); }
    vec3 unit() const { return *this / length(); }

    bool near_zero() const {
        const double s = 1e-8;
        return std::fabs(x) < s && std::fabs(y) < s && std::fabs(z) < s;
    }

    static vec3 random() {
        return vec3(random_double(), random_double(), random_double());
    }
    static vec3 random(double lo, double hi) {
        return vec3(random_double(lo,hi), random_double(lo,hi), random_double(lo,hi));
    }
};

inline vec3 operator*(double t, const vec3& v) { return v * t; }

vec3 random_in_unit_sphere() {
    while (true) {
        vec3 p = vec3::random(-1, 1);
        if (p.length_squared() < 1.0) return p;
    }
}
vec3 random_unit_vector() { return random_in_unit_sphere().unit(); }

vec3 random_in_unit_disk() {
    while (true) {
        vec3 p(random_double(-1,1), random_double(-1,1), 0);
        if (p.length_squared() < 1.0) return p;
    }
}

vec3 reflect(const vec3& v, const vec3& n) {
    return v - 2 * v.dot(n) * n;
}

vec3 refract(const vec3& uv, const vec3& n, double etai_over_etat) {
    double cos_theta = std::fmin((-uv).dot(n), 1.0);
    vec3 r_out_perp = etai_over_etat * (uv + cos_theta * n);
    vec3 r_out_parallel = -std::sqrt(std::fabs(1.0 - r_out_perp.length_squared())) * n;
    return r_out_perp + r_out_parallel;
}

// ---------------------------------------------------------------------------
//  ray
// ---------------------------------------------------------------------------
struct ray {
    vec3 origin, dir;
    ray() {}
    ray(const vec3& o, const vec3& d) : origin(o), dir(d) {}
    vec3 at(double t) const { return origin + dir * t; }
};

// ---------------------------------------------------------------------------
//  Materials
// ---------------------------------------------------------------------------
enum MatType { LAMBERTIAN, METAL, DIELECTRIC };

struct material {
    MatType type;
    vec3 albedo;      // base color (lambertian / metal)
    double fuzz;      // metal roughness (0 = mirror)
    double ir;        // index of refraction (glass)

    material() : type(LAMBERTIAN), albedo(0.5,0.5,0.5), fuzz(0), ir(1) {}
    static material lambertian(const vec3& a) {
        material m; m.type = LAMBERTIAN; m.albedo = a; return m;
    }
    static material metal(const vec3& a, double f) {
        material m; m.type = METAL; m.albedo = a; m.fuzz = (f < 1 ? f : 1); return m;
    }
    static material dielectric(double index) {
        material m; m.type = DIELECTRIC; m.ir = index; m.albedo = vec3(1,1,1); return m;
    }
};

// Schlick's approximation for glass reflectance.
double reflectance(double cosine, double ref_idx) {
    double r0 = (1 - ref_idx) / (1 + ref_idx);
    r0 = r0 * r0;
    return r0 + (1 - r0) * std::pow((1 - cosine), 5);
}

// ---------------------------------------------------------------------------
//  Hit record + sphere
// ---------------------------------------------------------------------------
struct hit_record {
    vec3 point;
    vec3 normal;     // always points against the incoming ray
    double t;
    bool front_face;
    material mat;

    void set_face_normal(const ray& r, const vec3& outward_normal) {
        front_face = r.dir.dot(outward_normal) < 0;
        normal = front_face ? outward_normal : -outward_normal;
    }
};

struct sphere {
    vec3 center;
    double radius;
    material mat;
    sphere(const vec3& c, double r, const material& m) : center(c), radius(r), mat(m) {}

    bool hit(const ray& r, double t_min, double t_max, hit_record& rec) const {
        vec3 oc = r.origin - center;
        double a = r.dir.length_squared();
        double half_b = oc.dot(r.dir);
        double c = oc.length_squared() - radius * radius;
        double disc = half_b * half_b - a * c;
        if (disc < 0) return false;
        double sqrtd = std::sqrt(disc);

        double root = (-half_b - sqrtd) / a;
        if (root < t_min || root > t_max) {
            root = (-half_b + sqrtd) / a;
            if (root < t_min || root > t_max) return false;
        }
        rec.t = root;
        rec.point = r.at(root);
        vec3 outward_normal = (rec.point - center) / radius;
        rec.set_face_normal(r, outward_normal);
        rec.mat = mat;
        return true;
    }
};

// ---------------------------------------------------------------------------
//  The world (a list of spheres)
// ---------------------------------------------------------------------------
struct world {
    std::vector<sphere> objects;
    void add(const sphere& s) { objects.push_back(s); }

    bool hit(const ray& r, double t_min, double t_max, hit_record& rec) const {
        hit_record temp;
        bool hit_anything = false;
        double closest = t_max;
        for (const auto& obj : objects) {
            if (obj.hit(r, t_min, closest, temp)) {
                hit_anything = true;
                closest = temp.t;
                rec = temp;
            }
        }
        return hit_anything;
    }
};

// ---------------------------------------------------------------------------
//  Scatter: given a hit, decide how the ray continues
// ---------------------------------------------------------------------------
bool scatter(const ray& r_in, const hit_record& rec, vec3& attenuation, ray& scattered) {
    if (rec.mat.type == LAMBERTIAN) {
        vec3 scatter_dir = rec.normal + random_unit_vector();
        if (scatter_dir.near_zero()) scatter_dir = rec.normal;
        scattered = ray(rec.point, scatter_dir);
        attenuation = rec.mat.albedo;
        return true;
    }
    else if (rec.mat.type == METAL) {
        vec3 reflected = reflect(r_in.dir.unit(), rec.normal);
        scattered = ray(rec.point, reflected + rec.mat.fuzz * random_in_unit_sphere());
        attenuation = rec.mat.albedo;
        return scattered.dir.dot(rec.normal) > 0;
    }
    else { // DIELECTRIC (glass)
        attenuation = vec3(1.0, 1.0, 1.0);
        double ratio = rec.front_face ? (1.0 / rec.mat.ir) : rec.mat.ir;

        vec3 unit_dir = r_in.dir.unit();
        double cos_theta = std::fmin((-unit_dir).dot(rec.normal), 1.0);
        double sin_theta = std::sqrt(1.0 - cos_theta * cos_theta);

        bool cannot_refract = ratio * sin_theta > 1.0;
        vec3 dir;
        if (cannot_refract || reflectance(cos_theta, ratio) > random_double())
            dir = reflect(unit_dir, rec.normal);          // total internal reflection
        else
            dir = refract(unit_dir, rec.normal, ratio);    // bend through the glass

        scattered = ray(rec.point, dir);
        return true;
    }
}

// ---------------------------------------------------------------------------
//  ray_color : the recursive heart of the renderer
// ---------------------------------------------------------------------------
vec3 ray_color(const ray& r, const world& w, int depth) {
    if (depth <= 0) return vec3(0, 0, 0);

    hit_record rec;
    // 0.001 avoids "shadow acne" from rays re-hitting their own surface.
    if (w.hit(r, 0.001, INF, rec)) {
        ray scattered;
        vec3 attenuation;
        if (scatter(r, rec, attenuation, scattered))
            return attenuation * ray_color(scattered, w, depth - 1);
        return vec3(0, 0, 0);
    }
    // Background: a vertical white-to-blue sky gradient.
    vec3 unit_dir = r.dir.unit();
    double a = 0.5 * (unit_dir.y + 1.0);
    return (1.0 - a) * vec3(1.0, 1.0, 1.0) + a * vec3(0.5, 0.7, 1.0);
}

// ---------------------------------------------------------------------------
//  Camera : positionable, with field-of-view and depth-of-field
// ---------------------------------------------------------------------------
struct camera {
    vec3 origin, lower_left, horizontal, vertical;
    vec3 u, v, w_axis;
    double lens_radius;

    camera(vec3 lookfrom, vec3 lookat, vec3 vup,
           double vfov_deg, double aspect, double aperture, double focus_dist) {
        double theta = deg2rad(vfov_deg);
        double h = std::tan(theta / 2);
        double vp_height = 2.0 * h;
        double vp_width  = aspect * vp_height;

        w_axis = (lookfrom - lookat).unit();
        u = vup.cross(w_axis).unit();
        v = w_axis.cross(u);

        origin = lookfrom;
        horizontal = focus_dist * vp_width  * u;
        vertical   = focus_dist * vp_height * v;
        lower_left = origin - horizontal/2 - vertical/2 - focus_dist * w_axis;
        lens_radius = aperture / 2;
    }

    ray get_ray(double s, double t) const {
        vec3 rd = lens_radius * random_in_unit_disk();
        vec3 offset = u * rd.x + v * rd.y;
        return ray(origin + offset,
                   lower_left + s*horizontal + t*vertical - origin - offset);
    }
};

// ---------------------------------------------------------------------------
//  Build the famous random scene
// ---------------------------------------------------------------------------
world random_scene() {
    world w;

    // Ground
    w.add(sphere(vec3(0, -1000, 0), 1000,
                 material::lambertian(vec3(0.5, 0.5, 0.5))));

    // Hundreds of small random spheres
    for (int a = -11; a < 11; a++) {
        for (int b = -11; b < 11; b++) {
            double choose = random_double();
            vec3 center(a + 0.9 * random_double(), 0.2, b + 0.9 * random_double());

            if ((center - vec3(4, 0.2, 0)).length() > 0.9) {
                if (choose < 0.8) {
                    // matte
                    vec3 albedo = vec3::random() * vec3::random();
                    w.add(sphere(center, 0.2, material::lambertian(albedo)));
                } else if (choose < 0.95) {
                    // metal
                    vec3 albedo = vec3::random(0.5, 1);
                    double fuzz = random_double(0, 0.5);
                    w.add(sphere(center, 0.2, material::metal(albedo, fuzz)));
                } else {
                    // glass
                    w.add(sphere(center, 0.2, material::dielectric(1.5)));
                }
            }
        }
    }

    // Three big "hero" spheres
    w.add(sphere(vec3( 0, 1, 0), 1.0, material::dielectric(1.5)));               // glass
    w.add(sphere(vec3(-4, 1, 0), 1.0, material::lambertian(vec3(0.4, 0.2, 0.1)))); // matte brown
    w.add(sphere(vec3( 4, 1, 0), 1.0, material::metal(vec3(0.7, 0.6, 0.5), 0.0))); // polished metal

    return w;
}

// ---------------------------------------------------------------------------
//  main
// ---------------------------------------------------------------------------
int main() {
    // --- Image quality. Lower these for fast test renders. ---
    const double aspect_ratio = 16.0 / 9.0;
    const int    width  = 1200;          // try 400 for a quick test
    const int    height = int(width / aspect_ratio);
    const int    samples_per_pixel = 500; // try 50 for a quick test
    const int    max_depth = 50;

    // --- Scene ---
    world w = random_scene();

    // --- Camera ---
    vec3 lookfrom(13, 2, 3);
    vec3 lookat(0, 0, 0);
    vec3 vup(0, 1, 0);
    double focus_dist = 10.0;
    double aperture   = 0.1;
    camera cam(lookfrom, lookat, vup, 20, aspect_ratio, aperture, focus_dist);

    // --- Render ---
    std::cout << "P3\n" << width << " " << height << "\n255\n";
    for (int j = height - 1; j >= 0; j--) {
        std::cerr << "\rScanlines remaining: " << j << "   " << std::flush;
        for (int i = 0; i < width; i++) {
            vec3 col(0, 0, 0);
            for (int s = 0; s < samples_per_pixel; s++) {
                double u = (i + random_double()) / (width - 1);
                double v = (j + random_double()) / (height - 1);
                ray r = cam.get_ray(u, v);
                col = col + ray_color(r, w, max_depth);
            }
            // Average + gamma-2 correction (sqrt).
            double scale = 1.0 / samples_per_pixel;
            double r_out = std::sqrt(col.x * scale);
            double g_out = std::sqrt(col.y * scale);
            double b_out = std::sqrt(col.z * scale);

            auto clamp = [](double x){ return x < 0 ? 0 : (x > 0.999 ? 0.999 : x); };
            std::cout << int(256 * clamp(r_out)) << ' '
                      << int(256 * clamp(g_out)) << ' '
                      << int(256 * clamp(b_out)) << '\n';
        }
    }
    std::cerr << "\nDone.\n";
    return 0;
}
