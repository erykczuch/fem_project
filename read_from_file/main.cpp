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
};

struct Node
{
    double x, y;
};

struct Element
{
    int ID[4];
    vector<Jacobian> J;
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

    ElemUniv(int npc) : npc(npc)
    {
        dN_dKsi.resize(npc);
        dN_dEta.resize(npc);

        for (int i = 0; i < npc; ++i) {
            dN_dKsi[i] = new double[4];
            dN_dEta[i] = new double[4];
        }
    }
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
    }


    file.close();
}

void fillElemUniv(ElemUniv* elemUniv)
{
    const double ksi[2] = { -(1.0 / sqrt(3.0)), (1.0 / sqrt(3.0))};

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
}

void jacobianSolve(Grid* grid, ElemUniv elemUniv)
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

            pc++;
        }
    }
}

int main()
{
	GlobalData globalData;
    Grid grid;

    readFromFile(&globalData, &grid, "Test2_4_4_MixGrid.txt");

    ElemUniv elemUniv(globalData.npc);
    fillElemUniv(&elemUniv);

    jacobianSolve(&grid, elemUniv);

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
            cout << endl;
            pointNr++;
        }
        elementNr++;
    }

    return 0;
}