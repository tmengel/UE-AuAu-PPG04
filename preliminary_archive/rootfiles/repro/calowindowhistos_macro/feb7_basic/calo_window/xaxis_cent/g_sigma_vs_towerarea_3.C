#ifdef __CLING__
#pragma cling optimize(0)
#endif
void g_sigma_vs_towerarea_3()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:44:34 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-49.48,-1.292655,280.3867,7.325045);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t Graph0_fx1061[9] = { 1, 4, 12, 30, 56, 90, 132, 169, 225 };
   Double_t Graph0_fy1061[9] = { 0.3163723, 0.6921965, 1.293407, 2.199781, 3.156609, 4.112055, 5.012352, 5.573468, 5.720576 };
   Double_t Graph0_fex1061[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t Graph0_fey1061[9] = { 0.0001019563, 0.000237495, 0.0004979519, 0.001022051, 0.001770977, 0.002735919, 0.003799661, 0.004629632, 0.005828646 };
   TGraphErrors *gre = new TGraphErrors(9,Graph0_fx1061,Graph0_fy1061,Graph0_fex1061,Graph0_fey1061);
   gre->SetName("Graph0");
   gre->SetTitle("Graph");
   gre->SetFillStyle(1000);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_Graph01061 = new TH1F("Graph_Graph01061","Graph",100,0,247.4);
   Graph_Graph01061->SetMinimum(0);
   Graph_Graph01061->SetMaximum(6.89416);
   Graph_Graph01061->SetDirectory(nullptr);
   Graph_Graph01061->SetStats(0);
   Graph_Graph01061->SetLineWidth(2);
   Graph_Graph01061->SetMarkerStyle(20);
   Graph_Graph01061->SetMarkerSize(1.2);
   Graph_Graph01061->GetXaxis()->SetTitle("A^{window} / A^{1 #times 1} ");
   Graph_Graph01061->GetXaxis()->SetNdivisions(505);
   Graph_Graph01061->GetXaxis()->SetLabelFont(42);
   Graph_Graph01061->GetXaxis()->SetLabelSize(0.05);
   Graph_Graph01061->GetXaxis()->SetTitleSize(0.05);
   Graph_Graph01061->GetXaxis()->SetTitleOffset(1.4);
   Graph_Graph01061->GetXaxis()->SetTitleFont(42);
   Graph_Graph01061->GetYaxis()->SetTitle("#bar{#sigma} [GeV]");
   Graph_Graph01061->GetYaxis()->SetLabelFont(42);
   Graph_Graph01061->GetYaxis()->SetLabelSize(0.05);
   Graph_Graph01061->GetYaxis()->SetTitleSize(0.05);
   Graph_Graph01061->GetYaxis()->SetTitleOffset(1.4);
   Graph_Graph01061->GetYaxis()->SetTitleFont(42);
   Graph_Graph01061->GetZaxis()->SetLabelFont(42);
   Graph_Graph01061->GetZaxis()->SetLabelSize(0.05);
   Graph_Graph01061->GetZaxis()->SetTitleSize(0.05);
   Graph_Graph01061->GetZaxis()->SetTitleOffset(1);
   Graph_Graph01061->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_Graph01061);
   
   
   TF1 *f11062 = new TF1("f1","[0]*(x^[1])",0,250, TF1::EAddToList::kNo);
   f11062->SetFillColor(19);
   f11062->SetFillStyle(0);
   f11062->SetMarkerStyle(20);
   f11062->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   f11062->SetLineColor(ci);
   f11062->SetLineStyle(2);
   f11062->SetLineWidth(2);
   f11062->SetChisquare(36557.21);
   f11062->SetNDF(8);
   f11062->GetXaxis()->SetLabelFont(42);
   f11062->GetXaxis()->SetLabelSize(0.05);
   f11062->GetXaxis()->SetTitleSize(0.05);
   f11062->GetXaxis()->SetTitleOffset(1.4);
   f11062->GetXaxis()->SetTitleFont(42);
   f11062->GetYaxis()->SetLabelFont(42);
   f11062->GetYaxis()->SetLabelSize(0.05);
   f11062->GetYaxis()->SetTitleSize(0.05);
   f11062->GetYaxis()->SetTitleOffset(1.4);
   f11062->GetYaxis()->SetTitleFont(42);
   f11062->SetParameter(0,0.3163723);
   f11062->SetParError(0,0);
   f11062->SetParLimits(0,0.3163723,0.3163723);
   f11062->SetParameter(1,0.5636804);
   f11062->SetParError(1,5.578154e-05);
   f11062->SetParLimits(1,0,0);
   f11062->SetParent(gre);
   gre->GetListOfFunctions()->Add(f11062);
   gre->Draw("ap");
   TLatex *   tex = new TLatex(0.45,0.45,"#it{#bf{sPHENIX}} Internal");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.45,0.38,"2024 Au+Au 200 GeV");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.45,0.31,"30 - 40 % Central");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   
   TLegend *leg = new TLegend(0.18,0.8,0.35,0.9,NULL,"brNDC");
   leg->SetBorderSize(0);
   leg->SetLineColor(1);
   leg->SetLineStyle(1);
   leg->SetLineWidth(1);
   leg->SetFillColor(0);
   leg->SetFillStyle(0);
   TLegendEntry *entry=leg->AddEntry("f1","k = 0.56 #pm 0.00","l");

   ci = TColor::GetColor("#ff0000");
   entry->SetLineColor(ci);
   entry->SetLineStyle(2);
   entry->SetLineWidth(2);
   entry->SetMarkerColor(1);
   entry->SetMarkerStyle(21);
   entry->SetMarkerSize(1);
   entry->SetTextFont(42);
   leg->Draw();
   c->Modified();
   c->SetSelected(c);
}
