/*---------------------------------------------------------------------------*\
Classe
    Foam::functionObjects::bilanSalle

Description
    Tableau de bord d'une salle de serveurs. Pour chaque face fonctionnelle
    (aspiration et rejet des baies, soufflage et reprise des climatiseurs),
    écrit à chaque exécution, sur une ligne :
        m     débit massique traversant la face (kg/s, positif s'il sort)
        T     température moyenne pondérée par le débit (K)
        Tmax  température maximale de la face (K)
        c     part d'air venant directement des climatiseurs, pondérée par
              le débit (si le scalaire existe)
    et le bilan : température moyenne de l'air de la salle.

Utilisation
    bilan
    {
        type        bilanSalle;
        libs        ("libsalleServeurs.so");
        patches     (R1_avant R1_arriere C1_soufflage C1_reprise);
        scalaire    c;
        executeControl  timeStep;
        writeControl    timeStep;
        writeInterval   1;
    }
\*---------------------------------------------------------------------------*/

#ifndef bilanSalle_H
#define bilanSalle_H

#include "fvMeshFunctionObject.H"
#include "logFiles.H"

namespace Foam
{
namespace functionObjects
{

class bilanSalle
:
    public fvMeshFunctionObject,
    public logFiles
{
    wordList patches_;
    word scalaire_;

    virtual void writeFileHeader(const label i);

public:

    TypeName("bilanSalle");

    bilanSalle(const word& name, const Time& runTime, const dictionary& dict);

    bilanSalle(const bilanSalle&) = delete;

    virtual ~bilanSalle()
    {}

    virtual bool read(const dictionary&);

    virtual wordList fields() const
    {
        return wordList(1, word("T"));
    }

    virtual bool execute()
    {
        return true;
    }

    virtual bool write();

    void operator=(const bilanSalle&) = delete;
};

}
}

#endif
