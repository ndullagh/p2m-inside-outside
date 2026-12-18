#include <iostream>
#include <utility>
#include <vector>
#include <Eigen/Dense>
#include "Model.h"
#include <random>
#include <algorithm>
#include <chrono>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <fstream>


#define TINYOBJLOADER_IMPLEMENTATION
#include "tiny_obj_loader.h"

#include <stdexcept>
#include <string>

struct ObjData {
    std::vector<Eigen::Vector3d> vertices;
    std::vector<Eigen::Vector3i> faces;
};

ObjData loadObj(const std::string& filename) {
    tinyobj::ObjReader reader;
    tinyobj::ObjReaderConfig config;
    config.triangulate = true;

    if (!reader.ParseFromFile(filename, config)) {
        throw std::runtime_error(
            "Could not load OBJ: " + reader.Error());
    }

    if (!reader.Warning().empty()) {
        std::cerr << reader.Warning() << '\n';
    }

    const auto& attrib = reader.GetAttrib();
    const auto& shapes = reader.GetShapes();

    ObjData data;

    //obj vertex positions stored as consecutive xyz vals
    for (std::size_t i = 0; i < attrib.vertices.size(); i += 3) {
        data.vertices.emplace_back(
            attrib.vertices[i],
            attrib.vertices[i + 1],
            attrib.vertices[i + 2]);
    }

    //each face = 3 vertex indices
    for (const auto& shape : shapes) {
        std::size_t indexOffset = 0;

        for (unsigned char faceVertexCount : shape.mesh.num_face_vertices) {
            if (faceVertexCount != 3) {
                throw std::runtime_error("OBJ face was not triangulated");
            }

            int a = shape.mesh.indices[indexOffset].vertex_index;
            int b = shape.mesh.indices[indexOffset + 1].vertex_index;
            int c = shape.mesh.indices[indexOffset + 2].vertex_index;

            data.faces.emplace_back(a, b, c);
            indexOffset += faceVertexCount;
        }
    }

    return data;
}

struct Classification {
    bool outside;
    int retries;
};

struct Result {
    bool crosses = false;
    Eigen::Vector3d barycentric = Eigen::Vector3d::Zero();

};

Result mollerTrumbore(Eigen::Vector3d origin, Eigen::Vector3d direction, Eigen::Vector3d v0, Eigen::Vector3d v1, Eigen::Vector3d v2, double eps=0.000001) {
    double baryEps = 1e-8;

    
    Eigen::Vector3d edge1 = v1 - v0;
    Eigen::Vector3d edge2 = v2 - v0;

    //compute determinant of ray and 2 triangle edges
    //get vector perpendicular both to ray direction and edge2

    Eigen::Vector3d h = direction.cross(edge2);
    


    //get dot product to project edge 1 onto perpendicular vector
    //gets volume of parallelepiped formed by direction, edge1 and edge2
    //if close to zero, ray and face are parallel

    double a = edge1.dot(h);


    if (-eps < a && a < eps) {
        return {false, {0, 0, 0}};
    }

    //check barycentric coords to make sure ray intersects
    //check ray intersection doesn't go past edge 2
    double f = 1.0 / a;
    Eigen::Vector3d s = origin - v0;
    double u = f * s.dot(h);
    if (u < -baryEps || u > 1.0 + baryEps) {
        return {false, {0, 0, 0}};
    }

    //check ray intersection doesnt go past edge1 or the final edge
    Eigen::Vector3d q = s.cross(edge1);
    double v = f * direction.dot(q);
    if (v < -baryEps || u + v > 1.0 + baryEps) {
        return {false, {0, 0, 0}};
    }

    //check that ray origin is actually in front of the face (pointing at it rather than away)
    double t = f * edge2.dot(q);
    if (t > eps) {
        return {true, {1.0 - u - v, u, v}};
    }

    return {false, {0, 0, 0}};
}


Classification insideOutside(
    Model& mesh,
    const Eigen::Vector3d& origin,
    int forcedRetries,
    unsigned int seed)
{
    double baryEps = 1e-8;
    const int maxAttempts = forcedRetries + 100;

    //gather unique edges from the triangle faces.
    std::set<std::pair<int, int>> uniqueEdges;
    for (int i = 0; i < mesh.num_faces(); ++i) {
        Eigen::Vector3i face = mesh.get_face(i);

        for (int j = 0; j < 3; ++j) {
            int a = face[j];
            int b = face[(j + 1) % 3];

            //make sure we dont get duplicate edges from different faces with one being the other way
            //so if one face has edge 1, 2 and another has 2, 1, they both get stored as 1, 2
            if (a > b) std::swap(a, b);

            //duplicate edges are overwritten. hence why it was important to make sure points are
            //always in ascending order
            uniqueEdges.emplace(a, b);
        }
    }

    //copy set of unique edges into a vector called edges
    std::vector<std::pair<int, int>> edges(
        uniqueEdges.begin(), uniqueEdges.end());

    if (edges.empty()) {
        throw std::runtime_error("Mesh has no edges");
    }

    std::mt19937 rng(seed);
    //decimal value from 0 to 1 to pick a point along an edge
    std::uniform_real_distribution<double> unit(0.0, 1.0);
    //decimal value from -1 to 1 to determine where the ray points when chosen randomly
    std::uniform_real_distribution<double> randomComponent(-1.0, 1.0);
    //random index out of the list of unique edges to direct a ray towards when forcing a retry
    std::uniform_int_distribution<std::size_t> pickEdge(0, edges.size() - 1);

    int retries = 0;

    for (int attempt = 0; attempt < maxAttempts; ++attempt) {
        Eigen::Vector3d dir;

        //if within the forced retry threshold, force a retry
        if (attempt < forcedRetries) {
            //aim at a random interior point on a randomly chosen edge.
            auto [a, b] = edges[pickEdge(rng)];
            double alongEdge = 0.1 + 0.8 * unit(rng);

            Eigen::Vector3d va = mesh.get_vertex(a);
            Eigen::Vector3d vb = mesh.get_vertex(b);
            Eigen::Vector3d edgePoint = (1.0 - alongEdge) * va
                                      + alongEdge * vb;

            //reverse engineer the direction from that, basically
            dir = edgePoint - origin;
        } else {
            // After the forced retries, try ordinary random directions.
            dir = Eigen::Vector3d(
                randomComponent(rng),
                randomComponent(rng),
                randomComponent(rng));
        }

        /*if endpoint chosen for the ray is too close to the ray's origin, the direction vector's
        length could wind up close to zero => BAD 
        just skip and try again*/
        if (dir.squaredNorm() < 1e-12) {
            continue;
        }
        dir.normalize();

        //counting up intersections to determine ray parity
        int intersections = 0;
        bool retryRay = false;

        for (int i = 0; i < mesh.num_faces(); ++i) {
            Eigen::Vector3i face = mesh.get_face(i);

            
            Result hit = mollerTrumbore(
                origin,
                dir,
                mesh.get_vertex(face[0]),
                mesh.get_vertex(face[1]),
                mesh.get_vertex(face[2]));

            if (hit.crosses) {
                //mincoeff() can be used to get the smallest component of a vector
                //grab the smallest component and if it's within eps of 0 consider it "too close for comfort"
                //and retry
                if (hit.barycentric.minCoeff() <= baryEps) {
                    retryRay = true;
                    break;
                }
                ++intersections;
            }
        }

        if (retryRay) {
            ++retries;

            //confirm the benchmark actually forced the requested retry.
            if (attempt < forcedRetries) {
                continue;
            }
        } else {
            //big problem if we ever get here. this means a ray intersected with and edge but 
            if (attempt < forcedRetries) {
                throw std::runtime_error(
                    "A forced edge ray did not trigger a retry");
            }

            return {intersections % 2 == 0, retries};
        }
    }

    throw std::runtime_error("Could not find an unambiguous ray");
}





int main() {
    std::ofstream csv("../benchmark.csv");
    if (!csv) {
        throw std::runtime_error("Could not create benchmark.csv");
    }

    csv << "subdivisions,faces,requested_retries,repetitions,median_us\n";

    //correctness testing
    struct KnownQuery {
        const char* name;
        Eigen::Vector3d point;
        bool expectedOutside;
    };

    // Load the smallest cube for the correctness check.

    const std::vector<KnownQuery> knownQueries = {
        {"center",       Eigen::Vector3d(0, 0, 0),   false},
        {"inside_offset",Eigen::Vector3d(0.5, -0.7, 0.9), false},
        {"outside_x",    Eigen::Vector3d(1.2, 0, 0), true},
        {"outside_corner", Eigen::Vector3d(2, 2, 2), true}
    };

    std::ofstream correctnessCsv("../correctness.csv");
    if (!correctnessCsv) {
        throw std::runtime_error("Could not create correctness.csv");
    }

    correctnessCsv
        << "subdivisions,faces,query,x,y,z,expected,correct_runs,total_runs\n";

    const int correctnessRuns = 20;

    const std::vector<int> subdivisions = {1, 2, 4, 8, 16, 32};

    for (int n : subdivisions) {
        //align with subdivided cube obj names
        const std::string filename =
            "../cube_n" + std::to_string(n) + ".obj";

        ObjData correctnessData = loadObj(filename);
        std::vector<std::pair<int, int>> correctnessSegments;
        Model correctnessMesh(correctnessData.vertices, correctnessSegments, correctnessData.faces, 10.0);

        for (std::size_t i = 0; i < knownQueries.size(); ++i) {
            const auto& test = knownQueries[i];
            int correctRuns = 0;

            for (int run = 0; run < correctnessRuns; ++run) {
                unsigned int seed =
                    70000u + static_cast<unsigned int>(i * correctnessRuns + run);

                Classification result = insideOutside(
                    correctnessMesh,
                    test.point,
                    0,
                    seed);

                if (result.outside == test.expectedOutside) {
                    ++correctRuns;
                }
            }

            correctnessCsv
                << n << ','
                << correctnessMesh.num_faces() << ','
                << test.name << ','
                << test.point.x() << ','
                << test.point.y() << ','
                << test.point.z() << ','
                << (test.expectedOutside ? "outside" : "inside") << ','
                << correctRuns << ','
                << correctnessRuns << '\n';
        }
    }

    //runtime testing

    
    const std::vector<int> retryCounts = {0, 1, 10, 100, 1000};
    const int repetitions = 21;


    for (int n : subdivisions) {
        // These names match the files generated by the Python script.
        const std::string filename =
            "../cube_n" + std::to_string(n) + ".obj";

        ObjData data = loadObj(filename);
        std::vector<std::pair<int, int>> segments;
        Model mesh(data.vertices, segments, data.faces, 10.0);

        for (int requestedRetries : retryCounts) {
            std::vector<double> times;

            for (int run = 0; run < repetitions; ++run) {
                unsigned int seed =
                    12345u
                    + static_cast<unsigned int>(n * 10000)
                    + static_cast<unsigned int>(requestedRetries * 100)
                    + static_cast<unsigned int>(run);

                auto start = std::chrono::steady_clock::now();

                Classification result = insideOutside(
                    mesh,
                    Eigen::Vector3d(0, 0, 0),
                    requestedRetries,
                    seed);

                auto end = std::chrono::steady_clock::now();

                double elapsedUs =
                    std::chrono::duration<double, std::micro>(end - start)
                        .count();

                times.push_back(elapsedUs);

                //ensure retries actually happened (or at least that number)
                if (result.retries < requestedRetries) {
                    throw std::runtime_error(
                        "Fewer retries occurred than requested");
                }
            }

            std::sort(times.begin(), times.end());
            double medianUs = times[times.size() / 2];

            csv << n << ','
                << mesh.num_faces() << ','
                << requestedRetries << ','
                << repetitions << ','
                << medianUs << '\n';
        }
    }
}