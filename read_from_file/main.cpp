#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <iomanip>
#include <cmath>
#include <String>

using namespace std;

struct Jacobian
{
    double J[2][2];
    double J1[2][2];
    double detJ;
    double dN_dx[4] = {};
    double dN_dy[4] = {};
};

struct Node
{
    double x, y;
    bool BC = false;
};

struct Element
{
    int ID[4] = {};
    double H[4][4] = {};
    vector<Jacobian> J;
    double Hbc[4][4] = {};
    double P[4] = {};
};

struct Grid
{
    int nN;
    int nE;
    vector<Element> elements;
    vector<Node> nodes;
};

struct GlobalData
{
    int SimulationTime;
    int SimulationStepTime;
    int Conductivity;
    int Alfa;
    int Tot;
    int InitialTemp;
    int Density;
    int SpecificHeat;
    int nN;
    int nE;
    int npc = 4;
};

struct ElemUniv
{
    int npc;
    vector<double*> dN_dKsi;
    vector<double*> dN_dEta;

    struct Surface
    {
        int npc;
        vector<double*> N;

        Surface(int npc) : npc(npc)
        {
            N.resize(npc);

            for (int i = 0; i < npc; i++) {
                N[i] = new double[4];
            }
        }
    };

    vector<Surface> surfaces;

    ElemUniv(int npc) : npc(npc)
    {
        dN_dKsi.resize(npc);
        dN_dEta.resize(npc);

        for (int i = 0; i < npc; ++i) {
            dN_dKsi[i] = new double[4];
            dN_dEta[i] = new double[4];
        }

        for (int i = 0; i < 4; ++i) {
            surfaces.emplace_back(sqrt(npc));
        }
    }
};

struct SOE
{
    vector<double*> HG = {};
    vector<double> PG = {};
    vector<double> TG = {};

    SOE(GlobalData gd) {
        HG.resize(gd.nN);
        PG.resize(gd.nN);
        TG.resize(gd.nN);

        for (int i = 0; i < gd.nN; i++) {
            HG[i] = new double[gd.nN];
            PG[i] = 0;
            for (int j = 0; j < gd.nN; j++) {
                HG[i][j] = 0;
            }
        }
    };
};

void readFromFile(GlobalData* globalData, Grid* grid, string filePath)
{
    ifstream file(filePath);
    string line;

    if (!file.is_open())
    {
        cout << "Could not open file!" << endl;
        return;
    }

    string word;
    while (file >> word)
    {
        if (word == "SimulationTime")
        {
            file >> word;
            globalData->SimulationTime = stoi(word);
        }
        else if (word == "SimulationStepTime")
        {
            file >> word;
            globalData->SimulationStepTime = stoi(word);
        }
        else if (word == "Conductivity")
        {
            file >> word;
            globalData->Conductivity = stoi(word);
        }
        else if (word == "Alfa")
        {
            file >> word;
            globalData->Alfa = stoi(word);
        }
        else if (word == "Tot")
        {
            file >> word;
            globalData->Tot = stoi(word);
        }
        else if (word == "InitialTemp")
        {
            file >> word;
            globalData->InitialTemp = stoi(word);
        }
        else if (word == "Density")
        {
            file >> word;
            globalData->Density = stoi(word);
        }
        else if (word == "SpecificHeat")
        {
            file >> word;
            globalData->SpecificHeat = stoi(word);
        }
        else if (word == "Nodes")
        {
            file >> word;
            if (word == "number")
            {
                file >> word;
                grid->nN = globalData->nN = stoi(word);
                grid->nodes.resize(grid->nN);
            }
        }
        else if (word == "Elements")
        {
            file >> word;
            if (word == "number")
            {
                file >> word;
                grid->nE = globalData->nE = stoi(word);
                grid->elements.resize(grid->nE);
            }
        }

        else if (word == "*Node")
        {
            for (int i = 0; i < grid->nN; i++)
            {
                string x_value, y_value;
                file >> word;
                file >> x_value;
                file >> y_value;

                Node node;
                node.x = stod(x_value);
                node.y = stod(y_value);

                grid->nodes[stoi(word) - 1] = node;
            }
        }

        else if (word == "*Element,")
        {
            file >> word;
            for (int i = 0; i < grid->nE; i++)
            {
                string ids[4];
                file >> word;
                file >> ids[0];
                file >> ids[1];
                file >> ids[2];
                file >> ids[3];

                Element element;
                element.ID[0] = stoi(ids[0]);
                element.ID[1] = stoi(ids[1]);
                element.ID[2] = stoi(ids[2]);
                element.ID[3] = stoi(ids[3]);
                element.J.resize(globalData->npc);

                grid->elements[stoi(word) - 1] = element;
            }
        }
        else if (word == "*BC")
        {
            for (int i = 0; i < 12; i++)
            {
                string id;
                file >> id;

                grid->nodes[stoi(id) - 1].BC = true;
                //cout << "id " << stoi(id) << endl;
            }
        }
    }

    file.close();
}

void fillElemUniv(ElemUniv* elemUniv)
{
    double ksi[2] = { -(1.0 / sqrt(3.0)), (1.0 / sqrt(3.0)) };

    int pc = 0;
    for (int i = 0; i < 2; i++)
    {
        for (int j = 0; j < 2; j++)
        {
            double xi = ksi[j];
            double eta = ksi[i];

            elemUniv->dN_dKsi[pc][0] = -0.25 * (1.0 - eta);
            elemUniv->dN_dKsi[pc][1] = 0.25 * (1.0 - eta);
            elemUniv->dN_dKsi[pc][2] = 0.25 * (1.0 + eta);
            elemUniv->dN_dKsi[pc][3] = -0.25 * (1.0 + eta);

            elemUniv->dN_dEta[pc][0] = -0.25 * (1.0 - xi);
            elemUniv->dN_dEta[pc][1] = -0.25 * (1.0 + xi);
            elemUniv->dN_dEta[pc][2] = 0.25 * (1.0 + xi);
            elemUniv->dN_dEta[pc][3] = 0.25 * (1.0 - xi);

            pc++;
        }
    }

    double ksi_N[4][2] = {
    { -(1.0 / sqrt(3.0)),  (1.0 / sqrt(3.0)) },
    {  1,  1 },
    {  (1.0 / sqrt(3.0)), -(1.0 / sqrt(3.0)) },
    { -1, -1 }
    };

    double eta_N[4][2] = {
        { -1, -1 },
        { -(1.0 / sqrt(3.0)),  (1.0 / sqrt(3.0)) },
        {  1,  1 },
        {  (1.0 / sqrt(3.0)), -(1.0 / sqrt(3.0)) }
    };

    for (int j = 0; j < sqrt(elemUniv->npc); j++) {
        for (int i = 0; i < 4; i++) {
			double xi = ksi_N[i][j];
			double et = eta_N[i][j];

			elemUniv->surfaces[i].N[j][0] = 0.25 * (1.0 - xi) * (1.0 - et);
			elemUniv->surfaces[i].N[j][1] = 0.25 * (1.0 + xi) * (1.0 - et);
			elemUniv->surfaces[i].N[j][2] = 0.25 * (1.0 + xi) * (1.0 + et);
			elemUniv->surfaces[i].N[j][3] = 0.25 * (1.0 - xi) * (1.0 + et); 
        }
    }
}

void jacobianAndHSolve(Grid* grid, ElemUniv elemUniv, GlobalData globalData)
{
    for (Element& element : grid->elements)
    {
        int pc = 0;
        for (Jacobian& j : element.J)
        {
            // jacobian J
            j.J[0][0] = elemUniv.dN_dKsi[pc][0] * grid->nodes[element.ID[0] - 1].x
                + elemUniv.dN_dKsi[pc][1] * grid->nodes[element.ID[1] - 1].x
                + elemUniv.dN_dKsi[pc][2] * grid->nodes[element.ID[2] - 1].x
                + elemUniv.dN_dKsi[pc][3] * grid->nodes[element.ID[3] - 1].x;
            j.J[0][1] = elemUniv.dN_dKsi[pc][0] * grid->nodes[element.ID[0] - 1].y
                + elemUniv.dN_dKsi[pc][1] * grid->nodes[element.ID[1] - 1].y
                + elemUniv.dN_dKsi[pc][2] * grid->nodes[element.ID[2] - 1].y
                + elemUniv.dN_dKsi[pc][3] * grid->nodes[element.ID[3] - 1].y;
            j.J[1][0] = elemUniv.dN_dEta[pc][0] * grid->nodes[element.ID[0] - 1].x
                + elemUniv.dN_dEta[pc][1] * grid->nodes[element.ID[1] - 1].x
                + elemUniv.dN_dEta[pc][2] * grid->nodes[element.ID[2] - 1].x
                + elemUniv.dN_dEta[pc][3] * grid->nodes[element.ID[3] - 1].x;
            j.J[1][1] = elemUniv.dN_dEta[pc][0] * grid->nodes[element.ID[0] - 1].y
                + elemUniv.dN_dEta[pc][1] * grid->nodes[element.ID[1] - 1].y
                + elemUniv.dN_dEta[pc][2] * grid->nodes[element.ID[2] - 1].y
                + elemUniv.dN_dEta[pc][3] * grid->nodes[element.ID[3] - 1].y;

            // determinant of jacobian detJ
            j.detJ = j.J[0][0] * j.J[1][1] - j.J[0][1] * j.J[1][0];

            // inverse of jacobian J1
            j.J1[0][0] = j.J[1][1] / j.detJ;
            j.J1[0][1] = -j.J[0][1] / j.detJ;
            j.J1[1][0] = -j.J[1][0] / j.detJ;
            j.J1[1][1] = j.J[0][0] / j.detJ;

            // dN_dx
            for (int i = 0; i < 4; i++) {
                j.dN_dx[i] = j.J1[0][0] * elemUniv.dN_dKsi[pc][i] + j.J1[0][1] * elemUniv.dN_dEta[pc][i];
            }

            // dN_dy
            for (int i = 0; i < 4; i++) {
                j.dN_dy[i] = j.J1[1][0] * elemUniv.dN_dKsi[pc][i] + j.J1[1][1] * elemUniv.dN_dEta[pc][i];
            }

            double H_pc[4][4];
            double H_pc_x[4][4];
            double H_pc_y[4][4];

            // H_pc_x   H_pc_y
            for (int i = 0; i < 4; i++)
            {
                for (int k = 0; k < 4; k++)
                {
                    H_pc_x[i][k] = j.dN_dx[i] * j.dN_dx[k];
                    H_pc_y[i][k] = j.dN_dy[i] * j.dN_dy[k];
                }
            }

            // H
            for (int i = 0; i < 4; i++)
            {
                for (int k = 0; k < 4; k++)
                {
                    H_pc[i][k] = globalData.Conductivity * (H_pc_x[i][k] + H_pc_y[i][k]) * j.detJ;
                    element.H[i][k] += H_pc[i][k];
                }
            }

            pc++;
        }
    }
}

void solveHG(SOE* soe, Grid grid, GlobalData globalData) {
    for (Element e : grid.elements) {
        for (int i = 0; i < 4; i++) {
            for (int j = 0; j < 4; j++) {
                soe->HG[e.ID[i] - 1][e.ID[j] - 1] += e.H[i][j] + e.Hbc[i][j];
            }
        }
    }

    cout << endl << "Macierz HG" << endl;
    for (int i = 0; i < globalData.nN; i++)
    {
        for (int j = 0; j < globalData.nN; j++)
        {
            cout << fixed << setprecision(2) << soe->HG[i][j] << "  ";
        }
        cout << endl;
    }
    cout << endl << endl;
}

void solveHbc(ElemUniv eU, Grid* grid, GlobalData globalData) {
    const int edgeNodes[4][2] = {
        {0, 1},
        {1, 2},
        {2, 3},
        {3, 0}
    };

    for (Element& e : grid->elements) {
        for (int k = 0; k < 4; k++) {
            Node& n1 = grid->nodes[e.ID[edgeNodes[k][0]] - 1];
            Node& n2 = grid->nodes[e.ID[edgeNodes[k][1]] - 1];
            if (n1.BC && n2.BC) {
                double dx = n2.x - n1.x;
                double dy = n2.y - n1.y;
                double detJ_pow = sqrt(dx * dx + dy * dy) / 2.0;
                for (int p = 0; p < sqrt(eU.npc); p++) {
                    for (int i = 0; i < 4; i++) {
                        for (int j = 0; j < 4; j++) {
                            e.Hbc[i][j] += globalData.Alfa * eU.surfaces[k].N[p][i] * eU.surfaces[k].N[p][j] * detJ_pow;
                        }
                    }
                }
            }
        }

    }

    /*int en = 1;
    for (Element& e : grid->elements) {
        cout << "Macierz Hbc elementu " << en << endl;
        for (int i = 0; i < 4; i++) {
            for (int j = 0; j < 4; j++) {
                cout << setw(8) << fixed << setprecision(2) << e.Hbc[i][j];
            }
            cout << endl;
        }
        cout << endl;
        en++;
    }*/
}

void solveP(ElemUniv eU, Grid* grid, GlobalData globalData) {
    const int edgeNodes[4][2] = {
        {0, 1},
        {1, 2},
        {2, 3},
        {3, 0}
    };

    for (Element& e : grid->elements) {
        for (int k = 0; k < 4; k++) {
            Node& n1 = grid->nodes[e.ID[edgeNodes[k][0]] - 1];
            Node& n2 = grid->nodes[e.ID[edgeNodes[k][1]] - 1];
            if (n1.BC && n2.BC) {
                double dx = n2.x - n1.x;
                double dy = n2.y - n1.y;
                double detJ_pow = sqrt(dx * dx + dy * dy) / 2.0;
                for (int i = 0; i < 4; i++) {
                    for (int p = 0; p < sqrt(eU.npc); p++) {
                        e.P[i] += globalData.Tot * globalData.Alfa * eU.surfaces[k].N[p][i] * detJ_pow;
                    }
                }
            }
        }
    }

    /*int en = 1;
    for (Element& e : grid->elements) {
        cout << "Macierz P elementu " << en << endl;
        for (int i = 0; i < 4; i++) {
            cout << setw(8) << fixed << setprecision(2) << e.P[i] << endl;
        }
        cout << endl;
        en++;
    }*/
}

void solvePG(SOE* soe, Grid grid, GlobalData globalData) {
    for (Element e : grid.elements) {
        for (int i = 0; i < 4; i++) {
            soe->PG[e.ID[i] - 1] += e.P[i];
        }
    }

    cout << endl << "Wektor PG" << endl;
    for (int i = 0; i < globalData.nN; i++)
    {
            cout << fixed << setprecision(2) << soe->PG[i]<< "  ";
    }
    cout << endl << endl;
}

void solveTG(SOE& soe, int nN)
{
    vector<vector<double>> A(nN, vector<double>(nN));
    vector<double> b(nN);

    for (int i = 0; i < nN; i++) {
        b[i] = soe.PG[i];
        for (int j = 0; j < nN; j++)
            A[i][j] = soe.HG[i][j];
    }

    for (int k = 0; k < nN; k++) {
        int piv = k;
        for (int i = k + 1; i < nN; i++)
            if (fabs(A[i][k]) > fabs(A[piv][k]))
                piv = i;
        swap(A[k], A[piv]);
        swap(b[k], b[piv]);

        for (int i = k + 1; i < nN; i++) {
            double f = A[i][k] / A[k][k];
            for (int j = k; j < nN; j++)
                A[i][j] -= f * A[k][j];
            b[i] -= f * b[k];
        }
    }

    for (int i = nN - 1; i >= 0; i--) {
        double s = b[i];
        for (int j = i + 1; j < nN; j++)
            s -= A[i][j] * soe.TG[j];
        soe.TG[i] = s / A[i][i];
    }

    cout << endl << "Wektor TG" << endl;
    for (int i = 0; i < nN; i++)
    {
        cout << fixed << setprecision(2) << soe.TG[i] << "  ";
    }
    cout << endl << endl;

}

int main()
{
    GlobalData globalData;
    Grid grid;

    readFromFile(&globalData, &grid, "Test2_4_4_MixGrid.txt");
    // Test1_4_4
    // Test2_4_4_MixGrid

    ElemUniv elemUniv(globalData.npc);
    fillElemUniv(&elemUniv);

    jacobianAndHSolve(&grid, elemUniv, globalData);

    //cout << "SimulationTime: " << globalData.SimulationTime << endl;
    //cout << "SimulationStepTime: " << globalData.SimulationStepTime << endl;
    //cout << "Conductivity: " << globalData.Conductivity << endl;
    //cout << "Alfa: " << globalData.Alfa << endl;
    //cout << "Tot: " << globalData.Tot << endl;
    //cout << "InitialTemp: " << globalData.InitialTemp << endl;
    //cout << "Density: " << globalData.Density << endl;
    //cout << "SpecificHeat: " << globalData.SpecificHeat << endl;
    //cout << "Nodes number: " << globalData.nN << endl;
    //cout << "Elements number: " << globalData.nE << endl << endl;;


    //cout << "Nodes:" << endl;
    //for (int i = 0; i < grid.nN; i++)
    //    cout << setw(2) << i + 1 << "," << setw(12) << grid.nodes[i].x << "," << setw(12) << grid.nodes[i].y << endl;
    //cout << endl;

    //cout << "Elements: " << endl;
    //for (int i = 0; i < grid.nE; i++)
    //{
    //    cout << i + 1 << "," << setw(5);
    //    for (int j = 0; j < 4; j++)
    //    {
    //        cout << grid.elements[i].ID[j] << ", ";
    //        if (j != 3)
    //            cout << setw(5);
    //    }
    //    cout << endl;
    //}


    const double coord = 1.0 / sqrt(3.0);
    const double ksi[2] = { -coord, coord };
    cout << "Kolejnosc punktow calkowania" << endl;
    int pc = 0;
    for (int i = 0; i < 2; i++)
    {
        for (int j = 0; j < 2; j++)
        {
            cout << "Punkt nr " << pc + 1 << endl;
            cout << "ksi = " << ksi[j] << " eta = " << ksi[i] << endl;
            pc++;
        }
    }
    cout << endl << "dN/dKsi" << endl;
    for (int p = 0; p < elemUniv.npc; p++)
    {
        for (int k = 0; k < 4; k++)
        {
            cout << elemUniv.dN_dKsi[p][k];
            if (k < 3)
                cout << " ";
        }
        cout << endl;
    }
    cout << endl << "dN/dEta" << endl;
    for (int p = 0; p < elemUniv.npc; p++)
    {
        for (int k = 0; k < 4; k++)
        {
            cout << elemUniv.dN_dEta[p][k];
            if (k < 3)
                cout << " ";
        }
        cout << endl;
    }
    cout << endl << "Temperature results" << endl;
    int elementNr = 1;

    for (Element& element : grid.elements)
    {
        cout << "Obliczenia macierzy Jakobiego dla elementu nr " << elementNr << endl;
        int pointNr = 1;
        for (Jacobian& jac : element.J)
        {
            cout << "Macierz Jakobiego dla " << pointNr << " punktu calkowania" << endl;
            cout << jac.J[0][0] << " " << jac.J[0][1] << endl;
            cout << jac.J[1][0] << " " << jac.J[1][1] << endl;
            cout << "DetJ = " << jac.detJ << " dla " << pointNr << " punktu calkowania" << endl;

            cout << endl << "wartosc dN/dx rowna sie" << endl;
            for (int i = 0; i < 4; i++)
            {
                cout << jac.dN_dx[i] << " ";
            }
            cout << endl;

            cout << "wartosc dN/dy rowna sie" << endl;
            for (int i = 0; i < 4; i++)
            {
                cout << jac.dN_dy[i] << " ";
            }
            cout << endl;
            pointNr++;
        }

        cout << endl << "Macierz H dla elementu " << elementNr << endl;;
        for (int i = 0; i < 4; i++)
        {
            for (int j = 0; j < 4; j++)
            {
                cout << element.H[i][j] << " ";
            }
            cout << endl;
        }
        cout << endl << endl;

        elementNr++;
    }

    // obliczanie warunkow brzegowych
    solveHbc(elemUniv, &grid, globalData);

    // obliczanie HG
    SOE soe(globalData);

    solveHG(&soe, grid, globalData);

    // obliczanie P lokalnych
    solveP(elemUniv, &grid, globalData);

    // obliczanie PG
    solvePG(&soe, grid, globalData);
    
    // obliczanie TG
    solveTG(soe, grid.nN);




    return 0;
}