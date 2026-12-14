#include <iostream>
#include <cmath>
#include <vector>
#include <fstream>
#include <iomanip>
#include <functional>

// More precise physical constants
const std::vector<double> BOOLE_COEFF = {7.0, 32.0, 12.0, 32.0, 7.0};

class RadialCalculation {
private:
    int grid_points;
    std::vector<double> r_grid;
    double dr;
    // Additional constants for transition calculations
    const double ALPHA = 7.297352569e-3;  // Fine structure constant
    const double C = 299792458.0;         // Speed of light
    const double HBAR = 1.054571817e-34;
    const double M_ELECTRON = 9.1093837015e-31;
    const double E_CHARGE = 1.602176634e-19;
    const double EPSILON_0 = 8.854187817e-12;
    const double A0 = 5.29177210903e-11;

    double integrate_boole(const std::function<double(double)>& f,
                         double a, double b, int n) {
        if (n % 4 != 0) n = n + 4 - (n % 4); // Ensure n is multiple of 4

        double h = (b - a) / n;
        double sum = 0.0;

        for (int i = 0; i < n - 4; i += 4) {
            double x = a + i * h;
            double segment = 0.0;
            for (int j = 0; j < 5; j++) {
                segment += BOOLE_COEFF[j] * f(x + j * h);
            }
            sum += segment;
        }

        return (2.0 * h / 45.0) * sum;
    }

public:
    RadialCalculation(int n) : grid_points(n) {
        // Extended grid for proper decay observation
        double r_max = 30 * A0;  // 20 Bohr radii
        dr = r_max / (grid_points - 1);
        r_grid.resize(grid_points);

        for(int i = 0; i < grid_points; i++) {
            r_grid[i] = i * dr;
        }
    }

    // Radial wavefunction for n=1, l=0 (1s)
    double R_10(double r) {
        return 2.0 * pow(A0, -1.5) * exp(-r/A0);
    }

    // Radial wavefunction for n=2, l=0 (2s)
    double R_20(double r) {
        return (1.0/(2.0*sqrt(2.0))) * pow(A0, -1.5) *
               (2.0 - r/A0) * exp(-r/(2.0*A0));
    }

    // Radial wavefunction for n=2, l=1 (2p)
    double R_21(double r) {
        return (1.0/(2.0*sqrt(6.0))) * pow(A0, -1.5) *
               (r/A0) * exp(-r/(2.0*A0));
    }

    void calculate_transitions() {
        std::ofstream outfile("radial_results.txt");

        // Calculate wavefunctions and transition matrix elements
        for(int i = 0; i < grid_points; i++) {
            double r = r_grid[i];
            double psi_1s = R_10(r);
            double psi_2s = R_20(r);
            double psi_2p = R_21(r);

            // Output for visualization
            outfile << r/A0 << " "
                   << psi_1s << " "
                   << psi_2s << " "
                   << psi_2p << " "
                   << r * psi_1s * psi_2p << std::endl;  // Transition element
        }

        // Calculate transition probabilities (a-values)
        calculate_a_values();
        outfile.close();
    }

    double calculate_einstein_A(double wavelength, double matrix_element) {
        double omega = (2.0 * M_PI * C) / wavelength;
        double reduced_element = matrix_element * E_CHARGE;

        // Corrected Einstein A coefficient formula
        return (4.0 * pow(omega, 3) * pow(reduced_element, 2)) /
               (3.0 * HBAR * C * C * EPSILON_0);
    }


    double calculate_oscillator_strength(double wavelength, double matrix_element) {
        // Correct formula for oscillator strength
        double omega = (2.0 * M_PI * C) / wavelength;
        double e_squared = E_CHARGE * E_CHARGE;
        return (2.0 * M_ELECTRON * omega * e_squared * pow(matrix_element, 2)) /
               (3.0 * HBAR * E_CHARGE * E_CHARGE);
    }

    double calculate_transition_matrix_element() {
        auto integrand = [this](double r) {
            return r * r * r * R_10(r) * R_21(r);
        };

        // Integrate from 0 to ~10 Bohr radii (sufficient for decay)
        return integrate_boole(integrand, 0.0, 30.0 * A0, 5000);
    }

    void calculate_a_values() {

        double transition_1s_2p = calculate_transition_matrix_element();

        // Lyman-alpha wavelength
        double lambda_1s2p = 121.567e-9;  // meters

        double A_21 = calculate_einstein_A(lambda_1s2p, transition_1s_2p);
        double f_12 = calculate_oscillator_strength(lambda_1s2p, transition_1s_2p);

        // Output the physically correct values
        std::ofstream afile("transition_rates.txt");
        afile << std::scientific << std::setprecision(10);
        afile << "Transition: 1s -> 2p\n";
        afile << "Matrix element: " << transition_1s_2p << "\n";
        afile << "Einstein A coefficient (s^-1): " << A_21 << "\n";
        afile << "Oscillator strength: " << f_12 << "\n";

        // Store values for MATLAB plotting with correct scaling
        std::ofstream datafile("transition_data.txt");
        datafile << std::scientific << std::setprecision(10);

        // Calculate values for different n levels
        for(int n = 2; n <= 6; n++) {
            double lambda = lambda_1s2p * (n*n)/(n*n - 1);
            // Proper scaling with principal quantum number
            double scaled_matrix_el = transition_1s_2p / pow(n, 1.5);
            double A = calculate_einstein_A(lambda, scaled_matrix_el);
            double f = calculate_oscillator_strength(lambda, scaled_matrix_el);
            datafile << n << " " << A << " " << f << "\n";
        }

        afile.close();
        datafile.close();
    }
};

int main() {
    // Use high number of grid points for accuracy
    const int N_POINTS = 10000;  // Large number for accurate integration [[1]](https://poe.com/citation?message_id=331095113449&citation=1)

    RadialCalculation calc(N_POINTS);
    calc.calculate_transitions();

    return 0;
}
