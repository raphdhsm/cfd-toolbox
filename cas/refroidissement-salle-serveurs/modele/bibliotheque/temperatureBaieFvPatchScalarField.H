/*---------------------------------------------------------------------------*\
Classe
    Foam::temperatureBaieFvPatchScalarField

Description
    Température de l'air rejeté par une baie informatique modélisée en « boîte
    noire » : l'air aspiré par la face avant ressort par la face arrière après
    avoir reçu la puissance des serveurs.

    La face avant est découpée en rangées de mailles de même altitude. L'air
    ressort à la hauteur où il est entré (mode parHauteur) : un point chaud en
    haut de la façade reste en haut à l'arrière. Avec le mode uniforme, toute la
    face arrière reçoit la température moyenne (modèle de Wibron et al., 2018).

    Sans inertie (capacite = 0) :
        Tarriere = Tavant + P/(m cp)

    Avec inertie, les serveurs d'une rangée sont une masse unique à la
    température Ts, d'efficacité d'échange e avec l'air qui la traverse :
        C dTs/dt = P - e m cp (Ts - Tavant)
        Tarriere = Tavant + e (Ts - Tavant)
    L'état permanent est le même que sans inertie.

    La condition sert aussi aux climatiseurs qui brassent l'air sans le
    refroidir (P = 0, capacite = 0, mode uniforme).

Utilisation
    <face arrière>
    {
        type        temperatureBaie;
        avant       R1_avant;       // face d'aspiration
        puissance   5180;           // W, constante ou fonction du temps
        mode        parHauteur;     // ou uniforme
        Cp          1004.4;         // J/(kg K)
        capacite    0;              // J/K, inertie de toute la baie
        efficacite  0.5;            // sans effet si capacite = 0
        value       uniform 300;
    }
\*---------------------------------------------------------------------------*/

#ifndef temperatureBaieFvPatchScalarField_H
#define temperatureBaieFvPatchScalarField_H

#include "fixedValueFvPatchFields.H"
#include "Function1.H"

namespace Foam
{

class temperatureBaieFvPatchScalarField
:
    public fixedValueFvPatchScalarField
{
    // Données

        word avant_;
        autoPtr<Function1<scalar>> puissance_;
        bool parHauteur_;
        scalar Cp_;
        scalar capacite_;
        scalar efficacite_;

        //- Température des serveurs, rangée par rangée, et sa valeur au début
        //  du pas de temps (vide sans inertie)
        scalarField Ts_;
        scalarField Ts0_;
        label indiceTemps_;

        //- Altitudes des rangées et rangée de chaque face (avant, arrière)
        scalarField rangees_;
        labelList rangeeAvant_;
        labelList rangeeArriere_;


    // Fonctions privées

        //- Altitudes distinctes d'un patch, toutes parties réunies
        scalarField altitudes(const fvPatch& p) const;

        //- Rangée la plus proche de chaque face
        labelList numeros(const fvPatch& p) const;

        void construireRangees();


public:

    TypeName("temperatureBaie");

    temperatureBaieFvPatchScalarField
    (
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&,
        const dictionary&
    );

    temperatureBaieFvPatchScalarField
    (
        const temperatureBaieFvPatchScalarField&,
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&,
        const fieldMapper&
    );

    temperatureBaieFvPatchScalarField
    (
        const temperatureBaieFvPatchScalarField&
    ) = delete;

    temperatureBaieFvPatchScalarField
    (
        const temperatureBaieFvPatchScalarField&,
        const DimensionedField<scalar, volMesh>&
    );

    virtual tmp<fvPatchScalarField> clone
    (
        const DimensionedField<scalar, volMesh>& iF
    ) const
    {
        return tmp<fvPatchScalarField>
        (
            new temperatureBaieFvPatchScalarField(*this, iF)
        );
    }

    virtual void updateCoeffs();

    virtual void write(Ostream&) const;
};

}

#endif
