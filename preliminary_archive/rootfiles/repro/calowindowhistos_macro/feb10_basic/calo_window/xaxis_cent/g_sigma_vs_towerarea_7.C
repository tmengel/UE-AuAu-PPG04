#ifdef __CLING__
#pragma cling optimize(0)
#endif
void g_sigma_vs_towerarea_7()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:33:50 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-49.48,-0.4543828,280.3867,2.574836);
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
   
   Double_t Graph0_fx1141[9] = { 1, 4, 12, 30, 56, 90, 132, 169, 225 };
   Double_t Graph0_fy1141[9] = { 0.1409025, 0.2953759, 0.529958, 0.8598081, 1.186246, 1.496149, 1.773957, 1.943642, 2.013582 };
   Double_t Graph0_fex1141[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t Graph0_fey1141[9] = { 4.797251e-05, 0.0001118141, 0.0002239722, 0.0004190432, 0.0006663597, 0.0009663246, 0.001295713, 0.001565438, 0.002012204 };
   TGraphErrors *gre = new TGraphErrors(9,Graph0_fx1141,Graph0_fy1141,Graph0_fex1141,Graph0_fey1141);
   gre->SetName("Graph0");
   gre->SetTitle("Graph");
   gre->SetFillStyle(1000);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_Graph01141 = new TH1F("Graph_Graph01141","Graph",100,0,247.4);
   Graph_Graph01141->SetMinimum(0);
   Graph_Graph01141->SetMaximum(2.423375);
   Graph_Graph01141->SetDirectory(nullptr);
   Graph_Graph01141->SetStats(0);
   Graph_Graph01141->SetLineWidth(2);
   Graph_Graph01141->SetMarkerStyle(20);
   Graph_Graph01141->SetMarkerSize(1.2);
   Graph_Graph01141->GetXaxis()->SetTitle("A^{window} / A^{1 #times 1} ");
   Graph_Graph01141->GetXaxis()->SetNdivisions(505);
   Graph_Graph01141->GetXaxis()->SetLabelFont(42);
   Graph_Graph01141->GetXaxis()->SetLabelSize(0.05);
   Graph_Graph01141->GetXaxis()->SetTitleSize(0.05);
   Graph_Graph01141->GetXaxis()->SetTitleOffset(1.4);
   Graph_Graph01141->GetXaxis()->SetTitleFont(42);
   Graph_Graph01141->GetYaxis()->SetTitle("#bar{#sigma} [GeV]");
   Graph_Graph01141->GetYaxis()->SetLabelFont(42);
   Graph_Graph01141->GetYaxis()->SetLabelSize(0.05);
   Graph_Graph01141->GetYaxis()->SetTitleSize(0.05);
   Graph_Graph01141->GetYaxis()->SetTitleOffset(1.4);
   Graph_Graph01141->GetYaxis()->SetTitleFont(42);
   Graph_Graph01141->GetZaxis()->SetLabelFont(42);
   Graph_Graph01141->GetZaxis()->SetLabelSize(0.05);
   Graph_Graph01141->GetZaxis()->SetTitleSize(0.05);
   Graph_Graph01141->GetZaxis()->SetTitleOffset(1);
   Graph_Graph01141->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_Graph01141);
   
   
   TF1 *f11142 = new TF1("f1","[0]*(x^[1])",0,250, TF1::EAddToList::kNo);
   f11142->SetFillColor(19);
   f11142->SetFillStyle(0);
   f11142->SetMarkerStyle(20);
   f11142->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   f11142->SetLineColor(ci);
   f11142->SetLineStyle(2);
   f11142->SetLineWidth(2);
   f11142->SetChisquare(51807.36);
   f11142->SetNDF(8);
   f11142->GetXaxis()->SetLabelFont(42);
   f11142->GetXaxis()->SetLabelSize(0.05);
   f11142->GetXaxis()->SetTitleSize(0.05);
   f11142->GetXaxis()->SetTitleOffset(1.4);
   f11142->GetXaxis()->SetTitleFont(42);
   f11142->GetYaxis()->SetLabelFont(42);
   f11142->GetYaxis()->SetLabelSize(0.05);
   f11142->GetYaxis()->SetTitleSize(0.05);
   f11142->GetYaxis()->SetTitleOffset(1.4);
   f11142->GetYaxis()->SetTitleFont(42);
   f11142->SetParameter(0,0.1409025);
   f11142->SetParError(0,0);
   f11142->SetParLimits(0,0.1409025,0.1409025);
   f11142->SetParameter(1,0.5210696);
   f11142->SetParError(1,5.588513e-05);
   f11142->SetParLimits(1,0,0);
   f11142->SetParent(gre);
   gre->GetListOfFunctions()->Add(f11142);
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
      tex = new TLatex(0.45,0.31,"70 - 80 % Central");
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
   TLegendEntry *entry=leg->AddEntry("f1","k = 0.52 #pm 0.00","l");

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
