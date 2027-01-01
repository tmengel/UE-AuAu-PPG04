#ifdef __CLING__
#pragma cling optimize(0)
#endif
void g_sigma_vs_towerarea_1()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:33:48 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-49.48,-1.955771,280.3867,11.0827);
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
   
   Double_t Graph0_fx1021[9] = { 1, 4, 12, 30, 56, 90, 132, 169, 225 };
   Double_t Graph0_fy1021[9] = { 0.4620842, 1.017877, 1.915889, 3.284829, 4.7411, 6.201952, 7.584663, 8.444773, 8.654212 };
   Double_t Graph0_fex1021[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t Graph0_fey1021[9] = { 0.0001171083, 0.0002722318, 0.0005835035, 0.001258017, 0.002277557, 0.003634992, 0.005161712, 0.006386135, 0.008262778 };
   TGraphErrors *gre = new TGraphErrors(9,Graph0_fx1021,Graph0_fy1021,Graph0_fex1021,Graph0_fey1021);
   gre->SetName("Graph0");
   gre->SetTitle("Graph");
   gre->SetFillStyle(1000);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_Graph01021 = new TH1F("Graph_Graph01021","Graph",100,0,247.4);
   Graph_Graph01021->SetMinimum(0);
   Graph_Graph01021->SetMaximum(10.43078);
   Graph_Graph01021->SetDirectory(nullptr);
   Graph_Graph01021->SetStats(0);
   Graph_Graph01021->SetLineWidth(2);
   Graph_Graph01021->SetMarkerStyle(20);
   Graph_Graph01021->SetMarkerSize(1.2);
   Graph_Graph01021->GetXaxis()->SetTitle("A^{window} / A^{1 #times 1} ");
   Graph_Graph01021->GetXaxis()->SetNdivisions(505);
   Graph_Graph01021->GetXaxis()->SetLabelFont(42);
   Graph_Graph01021->GetXaxis()->SetLabelSize(0.05);
   Graph_Graph01021->GetXaxis()->SetTitleSize(0.05);
   Graph_Graph01021->GetXaxis()->SetTitleOffset(1.4);
   Graph_Graph01021->GetXaxis()->SetTitleFont(42);
   Graph_Graph01021->GetYaxis()->SetTitle("#bar{#sigma} [GeV]");
   Graph_Graph01021->GetYaxis()->SetLabelFont(42);
   Graph_Graph01021->GetYaxis()->SetLabelSize(0.05);
   Graph_Graph01021->GetYaxis()->SetTitleSize(0.05);
   Graph_Graph01021->GetYaxis()->SetTitleOffset(1.4);
   Graph_Graph01021->GetYaxis()->SetTitleFont(42);
   Graph_Graph01021->GetZaxis()->SetLabelFont(42);
   Graph_Graph01021->GetZaxis()->SetLabelSize(0.05);
   Graph_Graph01021->GetZaxis()->SetTitleSize(0.05);
   Graph_Graph01021->GetZaxis()->SetTitleOffset(1);
   Graph_Graph01021->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_Graph01021);
   
   
   TF1 *f11022 = new TF1("f1","[0]*(x^[1])",0,250, TF1::EAddToList::kNo);
   f11022->SetFillColor(19);
   f11022->SetFillStyle(0);
   f11022->SetMarkerStyle(20);
   f11022->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   f11022->SetLineColor(ci);
   f11022->SetLineStyle(2);
   f11022->SetLineWidth(2);
   f11022->SetChisquare(43901.08);
   f11022->SetNDF(8);
   f11022->GetXaxis()->SetLabelFont(42);
   f11022->GetXaxis()->SetLabelSize(0.05);
   f11022->GetXaxis()->SetTitleSize(0.05);
   f11022->GetXaxis()->SetTitleOffset(1.4);
   f11022->GetXaxis()->SetTitleFont(42);
   f11022->GetYaxis()->SetLabelFont(42);
   f11022->GetYaxis()->SetLabelSize(0.05);
   f11022->GetYaxis()->SetTitleSize(0.05);
   f11022->GetYaxis()->SetTitleOffset(1.4);
   f11022->GetYaxis()->SetTitleFont(42);
   f11022->SetParameter(0,0.4620842);
   f11022->SetParError(0,0);
   f11022->SetParLimits(0,0.4620842,0.4620842);
   f11022->SetParameter(1,0.5709532);
   f11022->SetParError(1,4.78898e-05);
   f11022->SetParLimits(1,0,0);
   f11022->SetParent(gre);
   gre->GetListOfFunctions()->Add(f11022);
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
      tex = new TLatex(0.45,0.31,"10 - 20 % Central");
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
   TLegendEntry *entry=leg->AddEntry("f1","k = 0.57 #pm 0.00","l");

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
