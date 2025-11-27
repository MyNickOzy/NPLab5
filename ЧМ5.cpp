#include <iostream>
#include <cmath>
#include <iomanip>
#include <vector>
#include <limits>
#include <functional>

using namespace std;

// Класс для численного интегрирования
class NumericalIntegrator {
private:
    double a, b; // Границы интегрирования

public:
    // Конструктор
    NumericalIntegrator(double a_val, double b_val) : a(a_val), b(b_val) {}

    // Аналитически вычисленный интеграл от cos(x) на [a,b]
    double analytical_integral() const {
        return sin(b) - sin(a);
    }

    // Метод трапеций
    double trapezoid_method(double (*f)(double), int n) const {
        double h = (b - a) / n;
        double sum = 0.5 * (f(a) + f(b));

        for (int i = 1; i < n; i++) {
            double x = a + i * h;
            sum += f(x);
        }

        return sum * h;
    }

    // Метод Симпсона
    double simpson_method(double (*f)(double), int n) const {
        if (n % 2 != 0) n++; // Убеждаемся, что n четное

        double h = (b - a) / n;
        double sum = f(a) + f(b);

        for (int i = 1; i < n; i++) {
            double x = a + i * h;
            if (i % 2 == 0) {
                sum += 2.0 * f(x);
            }
            else {
                sum += 4.0 * f(x);
            }
        }

        return sum * h / 3.0;
    }

    // Функция преобразования координат для метода Гаусса
    double transform(double x) const {
        return (b - a) / 2.0 * x + (a + b) / 2.0;
    }

    // Метод Гаусса с двумя узлами
    double gauss_method_2nodes(double (*f)(double)) const {
        // Узлы и веса для метода Гаусса с 2 узлами
        const double x1 = -1.0 / sqrt(3.0);
        const double x2 = 1.0 / sqrt(3.0);
        const double w1 = 1.0;
        const double w2 = 1.0;

        return (b - a) / 2.0 * (w1 * f(transform(x1)) + w2 * f(transform(x2)));
    }

    // Составной метод Гаусса
    double composite_gauss_method(double (*f)(double), int n) const {
        double h = (b - a) / n;
        double sum = 0.0;
        for (int i = 0; i < n; i++) {
            double segment_a = a + i * h;
            double segment_b = a + (i + 1) * h;

            // Создаем временный интегратор для сегмента
            NumericalIntegrator segment_integrator(segment_a, segment_b);
            sum += segment_integrator.gauss_method_2nodes(f);
        }
        return sum;
    }

    // Уточнение по Ричардсону
    static double richardson_extrapolation(double I_h, double I_h2, int k) {
        double denominator = pow(2.0, k) - 1.0;
        if (fabs(denominator) < numeric_limits<double>::epsilon()) {
            return I_h2;
        }
        return I_h2 + (I_h2 - I_h) / denominator;
    }

    // Геттеры для границ
    double get_a() const { return a; }
    double get_b() const { return b; }
};

// Функция для вычисления порядка аппроксимации для четырех значений
double calculate_order_four(double I1, double I2, double I3, double I4, double I_star) {
    // Вычисляем погрешности относительно аналитического значения
    double error1 = fabs(I_star - I1);
    double error2 = fabs(I_star - I2);
    double error3 = fabs(I_star - I3);
    double error4 = fabs(I_star - I4);

    // Вычисляем порядок по трем парам
    if (error2 < 1e-30 || error3 < 1e-30 || error4 < 1e-30) {
        return 0.0;
    }

    double ratio1 = error1 / error2;
    double ratio2 = error2 / error3;
    double ratio3 = error3 / error4;

    if (ratio1 <= 0 || ratio2 <= 0 || ratio3 <= 0) {
        return 0.0;
    }

    double order1 = log(ratio1) / log(2.0);
    double order2 = log(ratio2) / log(2.0);
    double order3 = log(ratio3) / log(2.0);

    return (order1 + order2 + order3) / 3.0;
}

// Функция для точного вычисления разности
double exact_difference(double a, double b) {
    // Используем volatile для предотвращения оптимизаций
    volatile double temp_a = a;
    volatile double temp_b = b;
    return temp_a - temp_b;
}

void printTableHeader() {
    cout << setw(12) << "h" << " | "
        << setw(20) << "I*-I^h" << " | "
        << setw(16) << "(I*-I^h)" << " | "
        << setw(20) << "I^h/2-I^h" << " | "
        << setw(20) << "I^R" << " | "
        << setw(20) << "I*-I^R" << endl;
    cout << string(130, '-') << endl;
}

void printTableRow(double h, double error_h, double ratio, double difference, double I_R, double error_R) {
    cout << scientific;
    cout << setw(12) << setprecision(2) << h << " | ";
    cout << setw(20) << setprecision(15) << error_h << " | ";

    if (ratio > 1e10) {
        cout << setw(16) << "inf" << " | ";
    }
    else if (ratio < 1e-10) {
        cout << setw(16) << "0.00" << " | ";
    }
    else {
        cout << fixed << setw(16) << setprecision(2) << ratio << " | ";
    }

    cout << scientific << setw(20) << setprecision(15) << difference << " | ";
    cout << scientific << setw(20) << setprecision(18) << I_R << " | ";
    cout << scientific << setw(20) << setprecision(15) << error_R << endl;
}

// Функция cos(x) для интегрирования
double cos_func(double x) {
    return cos(x);
}

int main() {
    cout.precision(20);
    setlocale(LC_ALL, "Russian");

    const double a = 0.05;
    const double b = 0.66;

    // Создаем объект интегратора
    NumericalIntegrator integrator(a, b);

    // Аналитическое значение интеграла
    double I_star = integrator.analytical_integral();

    cout << "Аналитическое значение интеграла: " << scientific << setprecision(20) << I_star << endl;
    cout << "Функция: cos(x)" << endl;
    cout << "Отрезок: [" << a << ", " << b << "]" << endl << endl;

    // Четыре вложенные сетки: h, h/2, h/4, h/8
    vector<int> n_values = { 4, 8, 16, 32 };
    vector<double> h_values;

    for (int n : n_values) {
        h_values.push_back((b - a) / n);
    }

    // Методы интегрирования
    struct Method {
        string name;
        double (NumericalIntegrator::* function)(double (*)(double), int) const;
        int k;
    };

    vector<Method> methods = {
        {"Метод трапеций", &NumericalIntegrator::trapezoid_method, 2},
        {"Метод Симпсона", &NumericalIntegrator::simpson_method, 4},
        {"Метод Гаусса", &NumericalIntegrator::composite_gauss_method, 4}
    };

    // Для каждого метода
    for (const auto& method : methods) {
        cout << "=== " << method.name << " ===" << endl;
        cout << "Теоретический порядок аппроксимации: " << method.k << endl;

        vector<double> I_h_values;

        // Вычисляем интегралы для всех четырех шагов
        for (int n : n_values) {
            double I_h = (integrator.*(method.function))(cos_func, n);
            I_h_values.push_back(I_h);
        }

        // Вычисляем экспериментальный порядок аппроксимации
        double exp_order = calculate_order_four(I_h_values[0], I_h_values[1], I_h_values[2], I_h_values[3], I_star);
        cout << "Экспериментальный порядок аппроксимации: " << fixed << setprecision(10) << exp_order << endl << endl;

        // Заполняем таблицу для первых трех шагов (h, h/2, h/4)
        cout << "Таблица результатов:" << endl;
        printTableHeader();

        for (int i = 0; i < 3; i++) {
            double h = h_values[i];
            double I_h = I_h_values[i];
            double error_h = exact_difference(I_star, I_h);

            double ratio = 0.0;
            double difference = 0.0;
            double I_R = I_h; // По умолчанию
            double error_R = error_h;

            if (i == 0) {
                // Для h: отношение с h/2, разность с h/2, Ричардсон с h и h/2
                double I_h2 = I_h_values[1];
                double error_h2 = exact_difference(I_star, I_h2);
                ratio = (fabs(error_h2) > 1e-30) ? error_h / error_h2 : 0.0;
                difference = exact_difference(I_h2, I_h);
                I_R = NumericalIntegrator::richardson_extrapolation(I_h, I_h2, method.k);
                error_R = exact_difference(I_star, I_R);
            }
            else if (i == 1) {
                // Для h/2: отношение с h/4, разность с h/4, Ричардсон с h/2 и h/4
                double I_h4 = I_h_values[2];
                double error_h4 = exact_difference(I_star, I_h4);
                ratio = (fabs(error_h4) > 1e-30) ? error_h / error_h4 : 0.0;
                difference = exact_difference(I_h4, I_h);
                I_R = NumericalIntegrator::richardson_extrapolation(I_h, I_h4, method.k);
                error_R = exact_difference(I_star, I_R);
            }
            else {
                // Для h/4: отношение с h/8, разность с h/8, Ричардсон с h/4 и h/8
                double I_h8 = I_h_values[3];
                double error_h8 = exact_difference(I_star, I_h8);
                ratio = (fabs(error_h8) > 1e-30) ? error_h / error_h8 : 0.0;
                difference = exact_difference(I_h8, I_h);
                I_R = NumericalIntegrator::richardson_extrapolation(I_h, I_h8, method.k);
                error_R = exact_difference(I_star, I_R);
            }

            printTableRow(h, error_h, ratio, difference, I_R, error_R);
        }
        cout << endl;
    }

    // Простой метод Гаусса (не составной)
    cout << "=== Простой метод Гаусса с двумя узлами ===" << endl;
    cout << "Теоретический порядок аппроксимации: 3" << endl << endl;

    double I_gauss = integrator.gauss_method_2nodes(cos_func);
    double error_gauss = exact_difference(I_star, I_gauss);

    cout << "Значение интеграла (простой метод): " << scientific << setprecision(20) << I_gauss << endl;
    cout << "Погрешность (простой метод): " << scientific << setprecision(20) << error_gauss << endl;

    return 0;
}